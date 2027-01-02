// Included at the end of attraction.cu. Reuse its Hermite recurrence.
// L = -1 selects point charges. L = 0, 1, 2 selects a fitted source.
// Site derivatives follow by translation. Reduce the 128 lanes to one
// double atomic update per block and coordinate, as in qmmm_forces.h.
#include "global_memory_pool.h"
#include <algorithm>
namespace {
struct Source {
  double gamma, w[10];
  int atom;
};
struct GradientStorage : Storage {
  int2* atoms = nullptr;
  int* indices = nullptr;
  Source* sources = nullptr;
  double* dw = nullptr;
  ~GradientStorage() {
    cudaFree(indices);
    cudaFree(sources);
    cudaFree(atoms);
    cudaFree(dw);
  }
};
template <int N, int L>
__global__ void pair_sites(int np, const double4* pairs, const int2* atoms,
                           const double* dw, int ns, const double4* sites,
                           double* grad, const Source* sources,
                           const int* indices) {
  constexpr int M = count(N);
  __shared__ double4 tile[block];
  __shared__ double partial[3][4];
  __shared__ Source aux[L < 0 ? 1 : block];
  int tid = threadIdx.x, id = blockIdx.x * block + tid;
  bool valid = id < np;
  if constexpr (L >= 0) id = valid ? indices[id] : -1;
  bool active = valid && pairs[id].w > 0;
  double4 pair = active ? pairs[id] : make_double4(0, 0, 0, 1);
  int2 ab = active ? atoms[id] : make_int2(-1, -1);
  // Negative center codes mark pairs omitted from RI-J only.
  if (active && ab.x < 0) ab.x = -ab.x - 1;
  double response[M] = {}, site_weight[M][3];
#pragma unroll
  for (int m = 0; m < M; m++) {
#pragma unroll
    for (int d = 0; d < 3; d++) {
      size_t k = (size_t(id) * M + m) * 6 + d;
      site_weight[m][d] = active ? dw[k] + dw[k + 3] : 0;
    }
  }
  int ntiles = (ns + block - 1) / block;
  for (int t = blockIdx.y; t < ntiles; t += gridDim.y) {
    int start = ((blockIdx.x + t) % ntiles) * block;
    if (start + tid < ns) {
      if constexpr (L < 0)
        tile[tid] = sites[start + tid];
      else
        aux[tid] = sources[start + tid];
    }
    __syncthreads();
#pragma unroll 1
    for (int j = 0; j < block && start + j < ns; j++) {
      double c[3] = {};
      int site = start + j;
      if constexpr (L >= 0) site = aux[j].atom;
      if (active && !(ab.x == ab.y && ab.x == site) &&
          (L >= 0 || tile[j].w != 0)) {
        double r[M] = {};
        if constexpr (L < 0) {
          site_sum<N>(pair, tile[j], r);
        } else {
          const Source& src = aux[j];
          double4 prod = pair;
          prod.w = (pair.w / (pair.w + src.gamma)) * src.gamma;
          double4 target = sites[site];
          target.w = -1.0 / sqrt(pair.w + src.gamma);
          double h[count(N + L)] = {};
          site_sum<N + L>(prod, target, h);
#pragma unroll
          for (int d = 0; d <= N; d++) {
#pragma unroll
            for (int z = 0; z <= d; z++) {
#pragma unroll
              for (int y = 0; y <= d - z; y++) {
                int x = d - z - y;
                double val = 0;
#pragma unroll
                for (int m = L; m >= 0; m -= 2) {
#pragma unroll
                  for (int k = 0; k <= m; k++) {
#pragma unroll
                    for (int b = 0; b <= m - k; b++) {
                      int a = m - b - k;
                      val += src.w[index3(a, b, k)] *
                             h[index3(x + a, y + b, z + k)];
                    }
                  }
                }
                r[index3(x, y, z)] = val;
              }
            }
          }
        }
#pragma unroll
        for (int m = 0; m < M; m++) {
          response[m] += r[m];
#pragma unroll
          for (int d = 0; d < 3; d++) c[d] -= site_weight[m][d] * r[m];
        }
      }
#pragma unroll
      for (int off = 16; off > 0; off /= 2) {
#pragma unroll
        for (int d = 0; d < 3; d++)
          c[d] += __shfl_down_sync(0xffffffff, c[d], off);
      }
      if (tid % 32 == 0)
        for (int d = 0; d < 3; d++) partial[d][tid / 32] = c[d];
      __syncthreads();
      if (tid < 3) {
        double v = partial[tid][0] + partial[tid][1] + partial[tid][2] +
                   partial[tid][3];
        if (v != 0) atomicAdd(grad + 3 * site + tid, v);
      }
      __syncthreads();
    }
  }
  if (active) {
    for (int d = 0; d < 6; d++) {
      double v = 0;
#pragma unroll
      for (int m = 0; m < M; m++)
        v += response[m] * dw[(size_t(id) * M + m) * 6 + d];
      atomicAdd(grad + 3 * (d < 3 ? ab.x : ab.y) + d % 3, v);
    }
  }
}
}  // namespace
extern "C" int pair_gradient_cuda(int ns, const double* xyz,
                                  const double* charge, const int* counts,
                                  const double* pairs, const int* atoms,
                                  const double* dw, int nsrc, const int* meta,
                                  const double* coef, double* result) try {
  GradientStorage dev;
  std::vector<double4> sites(ns);
  for (int i = 0; i < ns; i++)
    sites[i] =
        make_double4(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2], charge[i]);
  int np = 0;
  size_t len = 0;
  for (int n = 1; n <= 7; n++) {
    np += counts[n - 1];
    len += size_t(counts[n - 1]) * 6 * count(n);
  }
  std::vector<Source> fit;
  int bounds[4] = {};
  for (int l = 0; l <= 2; l++) {
    for (int a = 0; a < nsrc; a++) {
      if (meta[2 * a + 1] != l) continue;
      Source src{};
      src.atom = meta[2 * a];
      src.gamma = coef[11 * a];
      for (int i = 0; i < 10; i++) src.w[i] = coef[11 * a + 1 + i];
      fit.push_back(src);
    }
    bounds[l + 1] = fit.size();
  }
  // Compact valid RI products within each degree. The site kernel
  // retains the complete spherical attraction list.
  std::vector<int> indices(np);
  int screened[7] = {}, base = 0;
  for (int l = 0; l < 7; l++) {
    for (int i = 0; i < counts[l]; i++)
      if (atoms[2 * (base + i)] >= 0 && pairs[4 * (base + i) + 3] > 0)
        indices[base + screened[l]++] = i;
    base += counts[l];
  }
  size_t need = size_t(np) * (sizeof(int) + sizeof(int2) + sizeof(double4)) +
                len * sizeof(double) + fit.size() * sizeof(Source) +
                size_t(ns) * (3 * sizeof(double) + sizeof(double4));
  if (GlobalMemoryPool::ensureDriverFreeVRAM(need) < need) {
    fprintf(stderr, "Insufficient CUDA memory for pair gradients\n");
    return int(cudaErrorMemoryAllocation);
  }
  TRY(cudaMalloc(&dev.indices, np * sizeof(int)));
  TRY(cudaMemcpy(dev.indices, indices.data(), np * sizeof(int),
                 cudaMemcpyHostToDevice));
  if (!fit.empty()) {
    TRY(cudaMalloc(&dev.sources, fit.size() * sizeof(Source)));
    TRY(cudaMemcpy(dev.sources, fit.data(), fit.size() * sizeof(Source),
                   cudaMemcpyHostToDevice));
  }
  TRY(cudaMalloc(&dev.sites, ns * sizeof(double4)));
  TRY(cudaMalloc(&dev.pairs, np * sizeof(double4)));
  TRY(cudaMalloc(&dev.atoms, np * sizeof(int2)));
  TRY(cudaMalloc(&dev.dw, len * sizeof(double)));
  TRY(cudaMalloc(&dev.out, 3 * ns * sizeof(double)));
  TRY(cudaMemcpy(dev.sites, sites.data(), ns * sizeof(double4),
                 cudaMemcpyHostToDevice));
  TRY(cudaMemcpy(dev.pairs, pairs, np * sizeof(double4),
                 cudaMemcpyHostToDevice));
  TRY(cudaMemcpy(dev.atoms, atoms, np * sizeof(int2), cudaMemcpyHostToDevice));
  TRY(cudaMemcpy(dev.dw, dw, len * sizeof(double), cudaMemcpyHostToDevice));
  TRY(cudaMemset(dev.out, 0, 3 * ns * sizeof(double)));
  int device = 0, sm = 0;
  TRY(cudaGetDevice(&device));
  TRY(cudaDeviceGetAttribute(&sm, cudaDevAttrMultiProcessorCount, device));
  // Extend coulomb_tile_y_for_launch to the point-charge batches.
  auto launch_grid = [sm](int x, int size) {
    int y = std::min(
        16, std::min((2 * sm + x - 1) / x, (size + block - 1) / block));
    return dim3(x, y);
  };
  int first = 0;
  size_t offset = 0;
  for (int n = 1; n <= 7; n++) {
    int size = counts[n - 1];
    if (!size) continue;
    auto& stream = dev.streams[n - 1];
    TRY(cudaStreamCreate(&stream));
    int grid = (size + block - 1) / block;
#define DISPATCH(L)                                                      \
  case L:                                                                \
    pair_sites<L, -1><<<launch_grid(grid, ns), block, 0, stream>>>(      \
        size, dev.pairs + first, dev.atoms + first, dev.dw + offset, ns, \
        dev.sites, dev.out, nullptr, nullptr);                           \
    break
    switch (n) {
      DISPATCH(1);
      DISPATCH(2);
      DISPATCH(3);
      DISPATCH(4);
      DISPATCH(5);
      DISPATCH(6);
      DISPATCH(7);
    }
#undef DISPATCH
    TRY(cudaGetLastError());
    int nr = screened[n - 1];
    if (nr && n <= 5) {
      for (int l = 0; l <= 2; l++) {
        int len = bounds[l + 1] - bounds[l];
        if (!len) continue;
#define FIT(D, L)                                                              \
  case D * 10 + L:                                                             \
    pair_sites<D, L>                                                           \
        <<<launch_grid((nr + block - 1) / block, len), block, 0, stream>>>(    \
            nr, dev.pairs + first, dev.atoms + first, dev.dw + offset, len,    \
            dev.sites, dev.out, dev.sources + bounds[l], dev.indices + first); \
    break
#define DEGREE(D) \
  FIT(D, 0);      \
  FIT(D, 1);      \
  FIT(D, 2)
        switch (n * 10 + l) {
          DEGREE(1);
          DEGREE(2);
          DEGREE(3);
          DEGREE(4);
          DEGREE(5);
        }
#undef DEGREE
#undef FIT
        TRY(cudaGetLastError());
      }
    }
    first += size;
    offset += size_t(size) * count(n) * 6;
  }
  for (auto stream : dev.streams)
    if (stream) TRY(cudaStreamSynchronize(stream));
  TRY(cudaMemcpy(result, dev.out, 3 * ns * sizeof(double),
                 cudaMemcpyDeviceToHost));
  return 0;
} catch (const std::exception& e) {
  fprintf(stderr, "CUDA pair gradients failed: %s\n", e.what());
  return -1;
}

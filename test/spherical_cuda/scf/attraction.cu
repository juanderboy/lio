// Experimental direct attraction for the spherical SCF test.
// As in the Cartesian qmmm_energy kernel, each thread accumulates one
// primitive pair using shared tiles of 128 sites. Degree replaces Cartesian
// shell type as the dispatch key. Nuclear and MM reductions stay separate.
#include <memory>
#include <cuda_runtime.h>

#include <cstdio>
#include <cmath>
#include <vector>

namespace {
constexpr int block = 128;
__host__ __device__ constexpr int count(int n) {
  return (n + 1) * (n + 2) * (n + 3) / 6;
}
__host__ __device__ constexpr int index3(int i, int j, int k) {
  int d = i + j + k;
  return d * (d + 1) * (d + 2) / 6 + k * (d + 1) - k * (k - 1) / 2 + j;
}
template <int N>
__device__ __forceinline__ void site_sum(double4 pair, double4 site,
                                         double* sum) {
  const double p = pair.w, x = pair.x - site.x, y = pair.y - site.y,
               z = pair.z - site.z;
  const double a = p * (x * x + y * y + z * z), ex = exp(-a);
  double f[N + 1];
  if (a > N + 1) {
    f[0] = 0.5 * sqrt(3.141592653589793 / a) * erf(sqrt(a));
#pragma unroll
    for (int m = 1; m <= N; m++) f[m] = ((2 * m - 1) * f[m - 1] - ex) / (2 * a);
  } else {
    double term = ex / (2 * N + 1), v = term;
#pragma unroll 1
    for (int k = 1; k <= 256; k++) {
      term *= a / (N + k + 0.5);
      v += term;
      if (term <= 2.220446049250313e-16 * v) break;
    }
    f[N] = v;
#pragma unroll
    for (int m = N; m > 0; m--) f[m - 1] = (2 * a * f[m] + ex) / (2 * m - 1);
  }
  // Descending degree preserves the preceding Boys order in place.
  // Match the axis tie break and compact indexing in the Fortran reference.
  double r[count(N)], scale = 1;
#pragma unroll
  for (int m = 0; m <= N; m++) {
    f[m] *= scale;
    scale *= -2 * p;
  }
#pragma unroll
  for (int m = N; m >= 0; m--) {
#pragma unroll
    for (int d = N - m; d > 0; d--) {
#pragma unroll
      for (int k = 0; k <= d; k++) {
#pragma unroll
        for (int j = 0; j <= d - k; j++) {
          int i = d - k - j, ax = i >= j && i >= k, ay = !ax && j >= k,
              az = !ax && !ay;
          int l = ax ? i : ay ? j : k;
          double v = (ax ? x : ay ? y : z) * r[index3(i - ax, j - ay, k - az)];
          if (l > 1)
            v += (l - 1) * r[index3(i - 2 * ax, j - 2 * ay, k - 2 * az)];
          r[index3(i, j, k)] = v;
        }
      }
    }
    r[0] = f[m];
  }
#pragma unroll
  for (int m = 0; m < count(N); m++) sum[m] -= site.w * r[m];
}
template <int N>
__global__ void potential(int np, const double4* pairs, int ns, int nq,
                          const double4* sites, double* out) {
  __shared__ double4 tile[block];
  const int lane = threadIdx.x, id = blockIdx.x * block + lane;
  const bool active = id < np;
  const double4 pair = active ? pairs[id] : make_double4(0, 0, 0, 1);
  for (int group = 0; group < 2; group++) {
    double sum[count(N)] = {};
    int end = group == 0 ? nq : ns;
    for (int a = group == 0 ? 0 : nq; a < end; a += block) {
      if (a + lane < end) tile[lane] = sites[a + lane];
      __syncthreads();
      if (active && pair.w > 0) {
#pragma unroll 1
        for (int s = 0; s < block && a + s < end; s++)
          site_sum<N>(pair, tile[s], sum);
      }
      __syncthreads();
    }
    if (active) {
      double fac = pair.w > 0 ? 6.283185307179586 / pair.w : 0;
#pragma unroll
      for (int m = 0; m < count(N); m++)
        out[(2 * id + group) * count(N) + m] = fac * sum[m];
    }
  }
}
struct Storage {
  double4 *sites = nullptr, *pairs = nullptr;
  double* out = nullptr;
  cudaStream_t streams[7] = {};
  size_t length = 0;
  ~Storage() {
    for (auto stream : streams)
      if (stream) cudaStreamDestroy(stream);
    cudaFree(out);
    cudaFree(pairs);
    cudaFree(sites);
  }
};
}  // namespace
#define TRY(expr)                                                 \
  do {                                                            \
    auto rc = (expr);                                             \
    if (rc != cudaSuccess) {                                      \
      fprintf(stderr, "%s: %s\n", #expr, cudaGetErrorString(rc)); \
      return int(rc);                                             \
    }                                                             \
  } while (0)
// The caller factors the auxiliary metric while the streams run.
extern "C" int attraction_cuda(int ns, int nq, const double* xyz,
                               const double* charge, const int* counts,
                               const double* pairs, void** token) try {
  auto owner = std::make_unique<Storage>();
  Storage& dev = *owner;
  std::vector<double4> sites(ns);
  for (int i = 0; i < ns; i++)
    sites[i] =
        make_double4(xyz[i * 3], xyz[i * 3 + 1], xyz[i * 3 + 2], charge[i]);
  int np = 0;
  size_t len = 0;
  for (int n = 0; n <= 6; n++) {
    np += counts[n];
    len += 2 * size_t(counts[n]) * count(n);
  }
  TRY(cudaMalloc(&dev.sites, ns * sizeof(double4)));
  TRY(cudaMalloc(&dev.pairs, np * sizeof(double4)));
  TRY(cudaMalloc(&dev.out, len * sizeof(double)));
  TRY(cudaMemcpy(dev.sites, sites.data(), ns * sizeof(double4),
                 cudaMemcpyHostToDevice));
  TRY(cudaMemcpy(dev.pairs, pairs, np * sizeof(double4),
                 cudaMemcpyHostToDevice));
  int first = 0;
  size_t offset = 0;
  for (int n = 0; n <= 6; n++) {
    if (!counts[n]) continue;
    TRY(cudaStreamCreate(&dev.streams[n]));
    int grid = (counts[n] + block - 1) / block;
#define LAUNCH(L)                                                           \
  case L:                                                                   \
    potential<L><<<grid, block, 0, dev.streams[n]>>>(                       \
        counts[n], dev.pairs + first, ns, nq, dev.sites, dev.out + offset); \
    break
    switch (n) {
      LAUNCH(0);
      LAUNCH(1);
      LAUNCH(2);
      LAUNCH(3);
      LAUNCH(4);
      LAUNCH(5);
      LAUNCH(6);
    }
    TRY(cudaGetLastError());
    first += counts[n];
    offset += 2 * size_t(counts[n]) * count(n);
  }
  dev.length = len;
  *token = owner.release();
  return 0;
} catch (const std::exception& e) {
  fprintf(stderr, "Preparing CUDA attraction failed: %s\n", e.what());
  return -1;
}
extern "C" int attraction_finish(void* token, double* out) {
  std::unique_ptr<Storage> dev(static_cast<Storage*>(token));
  for (auto stream : dev->streams)
    if (stream) TRY(cudaStreamSynchronize(stream));
  TRY(cudaMemcpy(out, dev->out, dev->length * sizeof(double),
                 cudaMemcpyDeviceToHost));
  return 0;
}

#ifdef SPHERICAL_PAIR_GRADIENT
#include "pair.cuh"
#endif

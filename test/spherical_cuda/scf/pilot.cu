#include "cuda/spherical_gradient.cuh"
#include "cuda/spherical_matrix.cuh"
#include <cub/device/device_reduce.cuh>
#include <memory>
#include <numeric>
using namespace spherical;
namespace {
struct Solve {
  std::vector<void*> mem;
  template <class T>
  T* alloc(size_t n, const T* src = nullptr) {
    T* p;
    check_cuda(cudaMalloc(&p, sizeof(T) * n));
    mem.push_back(p);
    if (src)
      check_cuda(cudaMemcpy(p, src, n * sizeof(T), cudaMemcpyHostToDevice));
    return p;
  }
  template <class T>
  T* copy(const std::vector<T>& v) {
    return alloc(v.size(), v.data());
  }
  std::vector<Shell> shells;
  std::vector<double2> prim;
  std::vector<int> offsets{0}, ids, map;
  std::vector<Term> terms;
  std::vector<unsigned> atom, nuc;
  std::vector<TileView> tiles;
  std::vector<size_t> start;
  cublasHandle_t handle{};
  std::unique_ptr<OrbitalCache> cache;
  Triangle tri{};
  GradientGrid grid{};
  int na, n, nat, batch;
  size_t len = 0, nt;
  double *matrix, *w, *out, *weighted, *energy, *packed, *grad;
  int* cols;
  unsigned* atoms;
  float* scratch;
  char* temp;
  ~Solve() {
    cache.reset();
    for (auto p : mem) cudaFree(p);
    if (handle) cublasDestroy(handle);
  }
};
std::unique_ptr<Solve> ctx;
}  // namespace
extern "C" void pilot_begin_() { ctx.reset(new Solve); }
extern "C" void pilot_shell_(int& l, int& first, int& a, int& np, int& nc,
                             double* xyz, double* exp, double* c, int* pw,
                             double* tr) {
  auto& s = *ctx;
  int rows = (l + 1) * (l + 2) / 2, width = 2 * l + 1;
  for (int u = 0; u < nc; u++) {
    Shell sh{};
    std::copy_n(xyz, 3, sh.center);
    sh.l = l;
    sh.first = first + u * width;
    sh.nprim = np;
    sh.prim = s.prim.size();
    s.shells.push_back(sh);
    for (int k = 0; k < np; k++)
      s.prim.push_back(make_double2(exp[k], c[u * np + k]));
    for (int m = 0; m < width; m++) {
      s.atom.push_back(a);
      for (int k = 0; k < rows; k++)
        if (tr[m * rows + k] != 0)
          s.terms.push_back(
              {pw[3 * k], pw[3 * k + 1], pw[3 * k + 2], tr[m * rows + k]});
      s.offsets.push_back(s.terms.size());
    }
  }
}
extern "C" void pilot_tile_(int& first, int& count, int& width, int* ids) {
  if (!width) return;
  auto& s = *ctx;
  size_t k = s.map.size();
  s.map.resize(k + s.shells.size());
  map_columns(s.shells, std::vector<int>(ids, ids + width), s.map.data() + k);
  s.tiles.push_back({first, count, width, nullptr});
  s.start.push_back(s.ids.size());
  for (int j = 0; j < width; j++) {
    s.ids.push_back(ids[j]);
    s.nuc.push_back(s.atom.at(ids[j]));
  }
}
extern "C" void pilot_grid_(int& na, int& n, int& nat, double3* points,
                            double* weights, int* home, double* raw,
                            double* xyz, double* rm, size_t& reserve) {
  auto& s = *ctx;
  s.na = na;
  s.n = n;
  s.nat = nat;
  s.nt = size_t(na) * (na + 1) / 2;
  if (cublasCreate(&s.handle) != CUBLAS_STATUS_SUCCESS)
    throw std::runtime_error("cuBLAS init");
  BasisView basis{s.alloc(n, points), s.copy(s.shells), s.copy(s.prim),
                  s.copy(s.offsets),  s.copy(s.terms),  int(s.shells.size())};
  auto local = s.copy(s.map);
  s.cols = s.copy(s.ids);
  s.atoms = s.copy(s.nuc);
  size_t work = 0, need = 0, peak = 0;
  int m = 0, big = 0;
  for (size_t i = 0; i < s.tiles.size(); i++) {
    auto& b = s.tiles[i];
    b.local = local + i * s.shells.size();
    work = std::max(work, gradient_workspace(b, nat, false));
    need += b.bytes();
    peak = std::max(peak, b.bytes());
    big = std::max(big, b.count);
    m = std::max(m, b.width);
  }
  std::vector<unsigned> row, col, centers(nat);
  for (int j = 0; j < m; j++)
    for (int i = 0; i <= j; i++) {
      row.push_back(i);
      col.push_back(j);
    }
  s.tri = {s.copy(row), s.copy(col), s.alloc<unsigned>(row.size())};
  std::iota(centers.begin(), centers.end(), 0);
  std::vector<GridSite> sites(nat);
  std::vector<GridSample> samples(n);
  for (int i = 0; i < nat; i++)
    sites[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2], rm[i], i};
  for (int i = 0; i < n; i++)
    samples[i] = {points[i].x, points[i].y, points[i].z,
                  weights[i],  raw[i],      home[i] - 1};
  auto pairs = s.alloc<PairGeometry>(size_t(nat) * nat);
  auto all = s.copy(centers);
  auto site = s.copy(sites);
  prepare_pairs<<<dim3((nat + 15) / 16, (nat + 15) / 16), dim3(16, 16)>>>(
      nat, all, site, pairs);
  check_cuda(cudaGetLastError());
  s.grid = {nat, site, all, pairs, s.copy(samples)};
  size_t per = 7 * (nat + 1) * sizeof(double);
  s.batch = std::min<size_t>(16384, std::max(work, size_t(52) << 20) / per);
  if (s.batch <= big) s.batch = 0;
  s.scratch = s.alloc<float>(std::max(work, s.batch * per) / sizeof(float));
  s.w = s.alloc(n, weights);
  s.out = s.alloc<double>(17 * big);
  s.matrix = s.alloc<double>(2 * size_t(na) * na);
  s.packed = s.alloc<double>(2 * s.nt);
  s.grad = s.alloc<double>(6 * nat);
  s.weighted = s.alloc<double>(n);
  s.energy = s.alloc<double>(1);
  check_cuda(cudaMemset(s.weighted, 0, n * sizeof(double)));
  check_cuda(cub::DeviceReduce::Sum(nullptr, s.len, s.weighted, s.energy, n));
  s.temp = s.alloc<char>(s.len);
  GlobalMemoryPool::init(-2., need, peak + reserve,
                         OrbitalCache::metadata_bound(s.tiles.size()));
  s.cache.reset(new OrbitalCache(basis, s.tiles));
  size_t free, total;
  check_cuda(cudaMemGetInfo(&free, &total));
  printf("Pilot XC CUDA: %zu tiles, %zu free bytes after cache\n",
         s.tiles.size(), free);
}
extern "C" void pilot_eval_(double* p, double* e, double* v, double* g,
                            int& force) {
  auto& s = *ctx;
  size_t nn = size_t(s.na) * s.na;
  bool same = std::equal(p, p + nn, p + nn);
  check_cuda(
      cudaMemcpy(s.matrix, p, 2 * nn * sizeof(double), cudaMemcpyHostToDevice));
  if (force)
    check_cuda(cudaMemset(s.grad, 0, 6 * s.nat * sizeof(double)));
  else
    check_cuda(cudaMemset(s.packed, 0, 2 * s.nt * sizeof(double)));
  for (size_t i = 0; i < s.tiles.size(); i++) {
    auto& b = s.tiles[i];
    auto ao = s.cache->get(i);
    evaluate_density(s.handle, b, ao, s.w + b.first, s.cols + s.start[i], s.na,
                     s.matrix, same, s.scratch, s.out, s.weighted + b.first);
    if (force)
      accumulate_gradient(s.handle, b, ao, s.out, s.atoms + s.start[i], s.grid,
                          same, s.scratch, s.grad, s.grad + 3 * s.nat,
                          s.batch ? s.weighted : nullptr);
    else
      accumulate_xc(s.handle, b, ao, s.out + 8 * b.count, s.cols + s.start[i],
                    s.na, same, s.scratch, s.tri, s.packed);
  }
  if (force) {
    if (s.batch)
      for (int a = 0; a < s.n; a += s.batch)
        weight_response(s.grid, a, std::min(s.batch, s.n - a), s.weighted + a,
                        s.grad + 3 * s.nat, s.scratch);
    std::vector<double> tmp(6 * s.nat);
    check_cuda(cudaMemcpy(tmp.data(), s.grad, tmp.size() * sizeof(double),
                          cudaMemcpyDeviceToHost));
    for (int i = 0; i < 3 * s.nat; i++) g[i] += tmp[i] + tmp[i + 3 * s.nat];
  } else {
    check_cuda(
        cub::DeviceReduce::Sum(s.temp, s.len, s.weighted, s.energy, s.n));
    check_cuda(cudaMemcpy(e, s.energy, sizeof(double), cudaMemcpyDeviceToHost));
    std::vector<double> tmp(s.nt * (same ? 1 : 2));
    check_cuda(cudaMemcpy(tmp.data(), s.packed, tmp.size() * sizeof(double),
                          cudaMemcpyDeviceToHost));
    for (int spin = 0; spin < 2; spin++) {
      size_t k = same ? 0 : spin * s.nt;
      for (int i = 0; i < s.na; i++)
        for (int j = i; j < s.na; j++)
          v[spin * nn + i * s.na + j] = v[spin * nn + j * s.na + i] = tmp[k++];
    }
  }
}
extern "C" void pilot_end_() { ctx.reset(); }

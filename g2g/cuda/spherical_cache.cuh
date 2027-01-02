#pragma once
#include "../global_memory_pool.h"
#include "kernels/spherical.cuh"
#include <algorithm>
#include <limits>
#include <vector>

namespace spherical {
inline void check_cuda(cudaError_t code) {
    if (code != cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}

// Non-owning device views. All inputs remain immutable for one partition.
// local maps each contraction to its first tile column (-1 when screened).
struct BasisView {
    const double3 *points;
    const Shell *shells;
    const double2 *prim;
    const int *offsets;
    const Term *terms;
    int contractions;
};
struct TileView {
    int first, count, width;
    const int *local;
    size_t bytes() const {
        if (first < 0 || count <= 0 || width <= 0 || !local ||
            size_t(count) > std::numeric_limits<size_t>::max()/(10*sizeof(float))/width)
            throw std::invalid_argument("Invalid spherical tile");
        return size_t(count)*width*10*sizeof(float);
    }
};

// Select complete contractions using the zero-based AO indices exported
// by partition_grid. Never silently include a partially screened shell.
inline void map_columns(const std::vector<Shell>& shells,
                        const std::vector<int>& ids,int *local) {
    size_t col=0;
    for (size_t k=0;k<shells.size();++k) {
        const auto &sh=shells[k];
        local[k]=-1;
        if (col==ids.size() || ids[col]!=sh.first) continue;
        local[k]=int(col);
        for (int j=0;j<2*sh.l+1;++j) {
            if (col>=ids.size() || ids[col]!=sh.first+j)
                throw std::invalid_argument("Incomplete spherical shell");
            ++col;
        }
    }
    if (col!=ids.size()) throw std::invalid_argument("Invalid tile AO order");
}

struct ResidentTile {
    TileView tile;
    float *output;
};
static __global__ void fill_resident(BasisView basis,const ResidentTile *groups) {
    const auto &g=groups[blockIdx.z];
    const auto &b=g.tile;
    evaluate_orbitals<float,float>(basis.points+b.first,b.count,b.width,
        basis.shells,basis.prim,basis.offsets,basis.terms,g.output,b.local);
}

// One geometry, one device, default stream. As in Partition::clear, destroy
// before reinitializing GlobalMemoryPool. Caller owns partition-wide init.
class OrbitalCache {
    struct Entry {
        TileView tile;
        float *data = nullptr;
        bool ready = false;
    };
    BasisView basis;
    std::vector<Entry> entries;
    int device;
    ResidentTile *batch=nullptr;
    unsigned batch_size=0, max_points=0;
    bool pending=false;
    float *scratch = nullptr;
    size_t capacity = 0, reserved = 0, hits = 0, builds = 0;

    void release() noexcept {
        if (batch) cudaFree(batch);
        if (scratch) cudaFree(scratch);
        for (auto &e : entries) if (e.data) {
            cudaFree(e.data);
            GlobalMemoryPool::dealloc(e.tile.bytes(),device);
        }
    }
public:
    OrbitalCache(const OrbitalCache&) = delete;
    OrbitalCache& operator=(const OrbitalCache&) = delete;
    OrbitalCache(BasisView view,const std::vector<TileView>& tiles):basis(view) {
        check_cuda(cudaGetDevice(&device));
        if (basis.contractions<=0 || basis.contractions>65535 || tiles.empty())
            throw std::invalid_argument("Invalid spherical partition");
        entries.reserve(tiles.size());
        try {
            for (const auto &tile : tiles) {
                const size_t bytes=tile.bytes();
                entries.push_back({tile});
                if (GlobalMemoryPool::tryAlloc(bytes)==0) {
                    float *ptr=nullptr;
                    cudaError_t status=cudaMalloc(&ptr,bytes);
                    if (status==cudaSuccess) {
                        entries.back().data=ptr;
                        reserved+=bytes;
                        continue;
                    }
                    GlobalMemoryPool::dealloc(bytes,device);
                    if (status!=cudaErrorMemoryAllocation) check_cuda(status);
                    cudaGetLastError(); // Recoverable allocation failure.
                }
                capacity=std::max(capacity,bytes);
            }
            if (capacity) check_cuda(cudaMalloc(&scratch,capacity));
            // Optional work list. Admission and the fallback remain per group.
            std::vector<ResidentTile> list;
            for (auto &e : entries) if (e.data) {
                list.push_back({e.tile,e.data});
                max_points=std::max(max_points,unsigned(e.tile.count));
            }
            if (list.size()>1 && list.size()<=65535) {
                batch_size=unsigned(list.size());
                const auto status=cudaMalloc(&batch,metadata_bytes());
                if (status==cudaErrorMemoryAllocation) {
                    cudaGetLastError();
                    batch=nullptr;
                    batch_size=0;
                    return; // Individual launches do not require the list.
                }
                check_cuda(status);
                check_cuda(cudaMemcpy(batch,list.data(),metadata_bytes(),cudaMemcpyHostToDevice));
                pending=true;
            }
        } catch (...) {
            release();
            throw;
        }
    }
    ~OrbitalCache() {
        int previous=device;
        cudaGetDevice(&previous);
        if (previous!=device) cudaSetDevice(device);
        release();
        if (previous!=device) cudaSetDevice(previous);
    }
    // Include this bound in extra_init_reserve when initializing the pool.
    static size_t metadata_bound(size_t groups) {
        return groups>1 && groups<=65535 ? groups*sizeof(ResidentTile) :
               (groups>65535 ? 65535*sizeof(ResidentTile) : 0);
    }
    size_t metadata_bytes() const { return size_t(batch_size)*sizeof(ResidentTile); }
    size_t resident_bytes() const { return reserved; }
    size_t scratch_bytes() const { return capacity; }
    size_t evaluations() const { return builds; }
    size_t cache_hits() const { return hits; }
    bool resident(size_t i) const { return entries.at(i).data!=nullptr; }

    // Enqueue the consumer on stream 0 before requesting the next group.
    // A streamed result aliases the shared workspace and is not retained.
    const float *get(size_t i) {
        int current;
        check_cuda(cudaGetDevice(&current));
        if (current!=device) throw std::logic_error("Wrong spherical cache device");
        auto &e=entries.at(i);
        if (e.ready) {
            ++hits;
            return e.data;
        }
        if (e.data && pending) {
            dim3 grid((max_points+127)/128,basis.contractions,batch_size);
            fill_resident<<<grid,128>>>(basis,batch);
            check_cuda(cudaGetLastError());
            for (auto &entry : entries) entry.ready=entry.data!=nullptr;
            builds+=batch_size;
            pending=false;
            return e.data;
        }
        const auto &b=e.tile;
        float *out=e.data ? e.data : scratch;
        dim3 blocks((unsigned(b.count)+127)/128,basis.contractions);
        orbitals<float><<<blocks,128>>>(basis.points+b.first,b.count,b.width,
            basis.shells,basis.prim,basis.offsets,basis.terms,out,b.local);
        check_cuda(cudaGetLastError());
        e.ready=e.data!=nullptr;
        ++builds;
        return out;
    }
};
} // namespace spherical

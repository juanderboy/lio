#include "fixture.cuh"
#include "cuda/spherical_cache.cuh"
#include <cstring>
#include <string>

template<class T> struct Device {
    T *ptr=nullptr;
    size_t bytes;
    double upload_ms;
    Device(const Device&)=delete;
    explicit Device(const std::vector<T>& host):bytes(host.size()*sizeof(T)) {
        CHECK(cudaMalloc(&ptr,bytes));
        auto start=std::chrono::steady_clock::now();
        CHECK(cudaMemcpy(ptr,host.data(),bytes,cudaMemcpyHostToDevice));
        CHECK(cudaStreamSynchronize(0));
        upload_ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        std::vector<T> copy(host.size());
        CHECK(cudaMemcpy(copy.data(),ptr,bytes,cudaMemcpyDeviceToHost));
        require(!memcmp(copy.data(),host.data(),bytes));
    }
    ~Device(){CHECK(cudaFree(ptr));}
};

void run(const std::string &path,int policy) {
    Fixture h((path+"/input.bin").c_str());
    FILE *f=fopen((path+"/grid.bin").c_str(),"rb");require(f);
    int n=h.n,nt;
    read_data(f,&nt,1);require(nt>1 && nt<=n);
    int aux;
    uint64_t ri;
    read_data(f,&aux,1);read_data(f,&ri,1);require(aux>0 && ri>0);
    // Model two spin densities and Focks, RI metric and three QM forces.
    const size_t reserve=ri+sizeof(double)*(4ULL*h.nao*h.nao+size_t(aux)*aux+9);
    std::vector<double> weights(n),raw(n);
    std::vector<int> home(n),map(nt*h.shells.size(),-1);
    read_data(f,weights.data(),n);read_data(f,home.data(),n);read_data(f,raw.data(),n);
    std::vector<TileView> tiles(nt);
    std::vector<std::vector<int>> ids(nt);
    int first=0;
    for(int i=0;i<nt;i++) {
        TileView &b=tiles[i];
        read_data(f,&b.first,1);read_data(f,&b.count,1);read_data(f,&b.width,1);
        require(b.first==first && b.count>0 && b.count<=n-first && b.width>0 && b.width<=h.nao);
        first+=b.count;
        ids[i].resize(b.width);read_data(f,ids[i].data(),b.width);
        map_columns(h.shells,ids[i],map.data()+i*h.shells.size());
    }
    require(first==n && fgetc(f)==EOF);fclose(f);
    std::vector<double> ref(size_t(n)*h.nao*10);
    f=fopen((path+"/cpu.bin").c_str(),"rb");require(f);
    read_data(f,ref.data(),ref.size());require(fgetc(f)==EOF);fclose(f);

    size_t free_before,total,free_after;
    CHECK(cudaMemGetInfo(&free_before,&total));
    Device<double3> points(h.points);
    Device<Shell> shells(h.shells);
    Device<double2> prim(h.prim);
    Device<Term> terms(h.terms);
    Device<int> offsets(h.offsets),local(map),owner(home);
    Device<double> w(weights),r(raw);
    BasisView basis{points.ptr,shells.ptr,prim.ptr,offsets.ptr,terms.ptr,int(h.shells.size())};
    size_t inputs=points.bytes+shells.bytes+prim.bytes+terms.bytes+offsets.bytes+
                  local.bytes+owner.bytes+w.bytes+r.bytes;
    double upload=points.upload_ms+shells.upload_ms+prim.upload_ms+terms.upload_ms+
                  offsets.upload_ms+local.upload_ms+owner.upload_ms+w.upload_ms+r.upload_ms;
    size_t need=0,peak=0;
    for(int i=0;i<nt;i++) {
        tiles[i].local=local.ptr+i*h.shells.size();
        need+=tiles[i].bytes();
        peak=std::max(peak,tiles[i].bytes());
    }
    // A reduced target exercises real tryAlloc failures without exhausting VRAM.
    const size_t target=policy==3 ? tiles.front().bytes() : policy==1 ? need/2 : need;
    GlobalMemoryPool::init(policy==0?0.0:-2.0,target,peak+reserve,OrbitalCache::metadata_bound(nt));
    const size_t budget=GlobalMemoryPool::getFreeMemory();
    {
        OrbitalCache cache(basis,tiles);
        int saved=0;
        size_t bytes=0,scratch=0;
        for(int i=0;i<nt;i++) {
            if(cache.resident(i)) { ++saved; bytes+=tiles[i].bytes(); }
            else scratch=std::max(scratch,tiles[i].bytes());
        }
        require(policy==0 ? saved==0 : policy==1 ? saved>0 && saved<nt :
                policy==3 ? saved==1 : saved==nt);
        require(bytes==cache.resident_bytes() && scratch==cache.scratch_bytes());
        require(budget==GlobalMemoryPool::getFreeMemory()+bytes);
        require(GlobalMemoryPool::getMinHeadroom()>=peak+reserve);
        double error=0;
        auto pass=[&](bool check) {
            for(int i=0;i<nt;i++) {
                auto data=cache.get(i);
                if(!check) continue;
                const auto &b=tiles[i];
                std::vector<float> v(b.bytes()/sizeof(float));
                CHECK(cudaMemcpy(v.data(),data,b.bytes(),cudaMemcpyDeviceToHost));
                for(int c=0;c<10;c++) for(int j=0;j<b.width;j++) for(int k=0;k<b.count;k++) {
                    double cpu=ref[(size_t(c)*h.nao+ids[i][j])*n+b.first+k];
                    double gpu=v[(size_t(c)*b.width+j)*b.count+k];
                    double d=std::abs(gpu-cpu)/(1+std::abs(cpu));
                    require(d<=3e-6);
                    error=std::max(error,d);
                }
            }
        };
        auto timed=[&]() {
            auto start=std::chrono::steady_clock::now();
            pass(false);
            CHECK(cudaDeviceSynchronize());
            return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        };
        double cold=timed();
        CHECK(cudaMemGetInfo(&free_after,&total));
        require(cache.evaluations()==size_t(nt));
        const size_t initial_hits=cache.cache_hits();
        require(initial_hits==(cache.metadata_bytes()?size_t(saved-1):0));
        pass(true);
        std::vector<double> times;
        for(int i=0;i<21;i++) times.push_back(timed());
        pass(true);
        require(cache.evaluations()==size_t(nt+23*(nt-saved)) && cache.cache_hits()-initial_hits==size_t(23*saved));
        std::sort(times.begin(),times.end());
        printf("reserve=%zu driver_delta=%lld upload_ms=%.6f ",reserve,
               static_cast<long long>(free_before)-static_cast<long long>(free_after),upload);
        printf("%s policy=%d resident=%d/%d inputs=%zu cache=%zu scratch=%zu total=%zu "
               "cold_ms=%.6f warm_ms=%.6f hits=%zu builds=%zu scaled=%.9g\n",
               path.c_str(),policy,saved,nt,inputs,bytes,scratch,inputs+bytes+scratch+cache.metadata_bytes(),
               cold,times[10],cache.cache_hits()-initial_hits,cache.evaluations(),error);
    }
    require(GlobalMemoryPool::getFreeMemory()==budget);
}
int main() {
    int column=-1;
    Shell p{};
    p.l=1;
    bool rejected=false;
    try { map_columns({p},{0,1},&column); }
    catch(const std::invalid_argument&) { rejected=true; }
    require(rejected);
    for(int policy:{2,1,0,3})
        for(auto path:{"original","shifted","original"}) run(path,policy);
}

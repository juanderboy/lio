#include "grid_fixture.cuh"
#include "cuda/spherical_matrix.cuh"
#include <cub/device/device_reduce.cuh>

template<class T> struct Work {
    T *ptr;
    size_t bytes;
    explicit Work(size_t count):bytes(count*sizeof(T)){CHECK(cudaMalloc(&ptr,bytes));}
    Work(const Work&)=delete;
    ~Work(){CHECK(cudaFree(ptr));}
};

int main(int argc,char **argv) {
    require(argc==2);
    Fixture h("input.bin");
    GridFixture g(h,".");
    const size_t n=h.n,nao=h.nao;
    std::vector<double> p(2*nao*nao);
    FILE *f=fopen("density.bin","rb");require(f);
    read_data(f,p.data(),p.size());require(fgetc(f)==EOF);fclose(f);
    const bool same=std::equal(p.begin(),p.begin()+nao*nao,p.begin()+nao*nao);
    std::vector<int> ids;
    std::vector<size_t> start;
    size_t need=0,peak=0,work=0;
    for (int i=0;i<g.nt;i++) {
        start.push_back(ids.size());
        ids.insert(ids.end(),g.ids[i].begin(),g.ids[i].end());
        size_t m=g.tiles[i].width;
        work=std::max(work,(same?1:2)*m*(m+g.tiles[i].count));
    }
    cublasHandle_t handle;
    require(cublasCreate(&handle)==CUBLAS_STATUS_SUCCESS);
    Device<double3> points(h.points);
    Device<Shell> shells(h.shells);
    Device<double2> prim(h.prim);
    Device<Term> terms(h.terms);
    Device<int> offsets(h.offsets),local(g.map),columns(ids),owner(g.home);
    Device<double> w(g.weights),r(g.raw),matrix(p);
    BasisView basis{points.ptr,shells.ptr,prim.ptr,offsets.ptr,terms.ptr,int(h.shells.size())};
    std::vector<TileView> active;
    for (int i=0;i<g.nt;i++) {
        auto &tile=g.tiles[i];
        tile.local=local.ptr+i*h.shells.size();
        if (!tile.width) continue;
        active.push_back(tile);
        need+=tile.bytes();
        peak=std::max(peak,tile.bytes());
    }
    Work<float> scratch(work);
    std::vector<unsigned> rows,cols;
    unsigned width=0;
    for (const auto &b:active) width=std::max(width,unsigned(b.width));
    for (unsigned j=0;j<width;j++) for(unsigned i=0;i<=j;i++) {
        rows.push_back(i);
        cols.push_back(j);
    }
    Device<unsigned> row(rows),col(cols);
    Work<unsigned> bigs(rows.size());
    Triangle triangle{row.ptr,col.ptr,bigs.ptr};
    Work<double> packed(nao*(nao+1)/2*(same?1:2));
    Work<double> output(17*n),weighted(n),energy(1);
    size_t len=0;
    CHECK(cub::DeviceReduce::Sum(nullptr,len,weighted.ptr,energy.ptr,int(n)));
    Work<char> temp(len);
    // local_xc skips empty tiles. Retain their zero planes in the full grid.
    CHECK(cudaMemset(output.ptr,0,output.bytes));
    CHECK(cudaMemset(weighted.ptr,0,weighted.bytes));
    const size_t fixed=points.bytes+shells.bytes+prim.bytes+terms.bytes+offsets.bytes+
        local.bytes+columns.bytes+owner.bytes+w.bytes+r.bytes+matrix.bytes+scratch.bytes+
        output.bytes+weighted.bytes+energy.bytes+temp.bytes+
        row.bytes+col.bytes+bigs.bytes+packed.bytes;
    const int policy=std::stoi(argv[1]);
    require(policy==0 || policy==1 || policy==2);
    GlobalMemoryPool::init(policy? -2.:0.,policy==1?need/2:need,
        peak+g.ri+8*(2*nao*nao+size_t(g.aux)*g.aux+3*size_t(*std::max_element(g.home.begin(),g.home.end()))),
        OrbitalCache::metadata_bound(g.nt));
    const auto budget=GlobalMemoryPool::getFreeMemory();
    {
        OrbitalCache cache(basis,active);
        int saved=0;
        for(size_t i=0;i<active.size();i++) saved+=cache.resident(i);
        auto pass=[&](FILE *samples=nullptr){
            const auto begin=std::chrono::steady_clock::now();
            CHECK(cudaMemsetAsync(packed.ptr,0,packed.bytes));
            size_t group=0;
            for(int i=0;i<g.nt;i++) {
                const auto &b=g.tiles[i];
                if (!b.width) continue;
                const float *ao=cache.get(group++);
                evaluate_density(handle,b,ao,w.ptr+b.first,columns.ptr+start[i],
                    h.nao,matrix.ptr,same,scratch.ptr,output.ptr+size_t(17)*b.first,
                    weighted.ptr+b.first);
                if (samples) {
                    // Inspect W separately from timings, before scratch is reused.
                    const size_t count=size_t(b.count)*b.width;
                    const float *W=scratch.ptr+size_t(same?1:2)*b.width*b.width;
                    std::vector<float> host(count*(same?1:2));
                    CHECK(cudaMemcpy(host.data(),W,host.size()*sizeof(float),cudaMemcpyDeviceToHost));
                    for(int spin=0;spin<2;spin++) for(int j=0;j<b.width;j++) {
                        const auto *v=host.data()+(same?0:spin*count)+j*b.count;
                        float sample[3]={v[0],v[b.count/2],v[b.count-1]};
                        require(fwrite(sample,sizeof(float),3,samples)==3);
                    }
                }
                accumulate_xc(handle,b,ao,output.ptr+size_t(17)*b.first+8*b.count,
                    columns.ptr+start[i],h.nao,same,scratch.ptr,triangle,packed.ptr);
            }
            CHECK(cub::DeviceReduce::Sum(temp.ptr,len,weighted.ptr,energy.ptr,int(n)));
            CHECK(cudaDeviceSynchronize());
            return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
        };
        double cold=pass();
        std::vector<double> times;
        for(int rep=0;rep<5;rep++) times.push_back(pass());
        std::sort(times.begin(),times.end());
        // Check that reusing scratch and resetting the accumulator are
        // independent of the optional projection download.
        std::vector<double> timed(packed.bytes/sizeof(double));
        CHECK(cudaMemcpy(timed.data(),packed.ptr,packed.bytes,cudaMemcpyDeviceToHost));
        FILE *samples=fopen("gpu_projected.bin","wb");require(samples);
        pass(samples);
        require(fclose(samples)==0);
        require(cache.evaluations()==active.size()+6*(active.size()-saved));
        std::vector<double> vxc(packed.bytes/sizeof(double));
        CHECK(cudaMemcpy(vxc.data(),packed.ptr,packed.bytes,cudaMemcpyDeviceToHost));
        require(timed==vxc);
        f=fopen("gpu_vxc.bin","wb");require(f);
        require(fwrite(vxc.data(),sizeof(double),vxc.size(),f)==vxc.size() && fclose(f)==0);
        double exc;
        CHECK(cudaMemcpy(&exc,energy.ptr,sizeof(double),cudaMemcpyDeviceToHost));
        std::vector<double> result(17*n);
        CHECK(cudaMemcpy(result.data(),output.ptr,output.bytes,cudaMemcpyDeviceToHost));
        f=fopen("gpu.bin","wb");require(f);
        require(fwrite(result.data(),sizeof(double),result.size(),f)==result.size());
        require(fwrite(&exc,sizeof(double),1,f)==1 && fclose(f)==0);
        printf("channels=%d saved=%d/%d bytes=%zu cold_ms=%.5f warm_ms=%.5f Exc=%.15g\n",
            same?1:2,saved,int(active.size()),fixed+cache.metadata_bytes()+cache.resident_bytes()+
            cache.scratch_bytes(),cold,times[2],exc);
    }
    require(GlobalMemoryPool::getFreeMemory()==budget);
    require(cublasDestroy(handle)==CUBLAS_STATUS_SUCCESS);
}

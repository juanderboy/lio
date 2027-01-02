#include "grid_fixture.cuh"
#include "cuda/spherical_gradient.cuh"
#include <numeric>

int main(int argc,char **argv) {
    require(argc==2 || argc==3);
    const bool once=argc==3 && std::string(argv[2])=="once";
    const bool direct=argc==3 && std::string(argv[2])=="direct";
    require(argc==2 || once || direct);
    const int policy=std::stoi(argv[1]);
    require(policy>=0 && policy<=2);
    Fixture h("input.bin");
    GridFixture g(h,".");
    const size_t nao=h.nao;
    std::vector<double> p(2*nao*nao);
    FILE *f=fopen("density.bin","rb");require(f);
    read_data(f,p.data(),p.size());require(fgetc(f)==EOF);fclose(f);
    const bool same=std::equal(p.begin(),p.begin()+nao*nao,p.begin()+nao*nao);
    int nat;
    f=fopen("sites.bin","rb");require(f);
    read_data(f,&nat,1);require(nat>0 && nat<=1000);
    std::vector<double> xyz(3*nat),rm(nat);
    std::vector<unsigned> centers(nat),atom(nao),atoms;
    read_data(f,xyz.data(),xyz.size());read_data(f,rm.data(),rm.size());
    read_data(f,atom.data(),nao);require(fgetc(f)==EOF);fclose(f);
    std::iota(centers.begin(),centers.end(),0);
    std::vector<GridSite> sites(nat);
    for(int i=0;i<nat;i++) {
        require(rm[i]>0);
        sites[i]={xyz[3*i],xyz[3*i+1],xyz[3*i+2],rm[i],i};
    }
    std::vector<GridSample> samples(h.n);
    for(int i=0;i<h.n;i++) {
        auto a=h.points[i];
        require(g.home[i]>0 && g.home[i]<=nat);
        samples[i]={a.x,a.y,a.z,g.weights[i],g.raw[i],g.home[i]-1};
    }
    cublasHandle_t handle;
    require(cublasCreate(&handle)==CUBLAS_STATUS_SUCCESS);
    Device<double3> points(h.points);
    Device<Shell> shells(h.shells);
    Device<double2> prim(h.prim);
    Device<Term> terms(h.terms);
    Device<int> offsets(h.offsets),local(g.map);
    Device<double> w(g.weights),matrix(p);
    BasisView basis{points.ptr,shells.ptr,prim.ptr,offsets.ptr,terms.ptr,int(h.shells.size())};
    std::vector<int> ids;
    std::vector<size_t> start;
    std::vector<TileView> tiles;
    size_t need=0,peak=0,work=0,max_points=0;
    for(int i=0;i<g.nt;i++) {
        auto b=g.tiles[i];
        if (!b.width) continue;
        b.local=local.ptr+i*h.shells.size();
        tiles.push_back(b);
        start.push_back(ids.size());
        for(int id:g.ids[i]) {
            require(atom[id]<unsigned(nat));
            ids.push_back(id);atoms.push_back(atom[id]);
        }
        max_points=std::max(max_points,size_t(b.count));
        work=std::max(work,gradient_workspace(b,nat,same));
        need+=b.bytes();peak=std::max(peak,b.bytes());
    }
    Device<int> columns(ids);
    Device<unsigned> nuclei(atoms),all(centers);
    Device<GridSite> site(sites);
    Device<GridSample> sample(samples);
    Work<PairGeometry> pairs(size_t(nat)*nat);
    prepare_pairs<<<dim3((nat+15)/16,(nat+15)/16),dim3(16,16)>>>(nat,all.ptr,site.ptr,pairs.ptr);
    CHECK(cudaGetLastError());
    GradientGrid grid{nat,site.ptr,all.ptr,pairs.ptr,sample.ptr};
    // Budget all mandatory storage before cache admission. Limit the seven
    // Becke planes to 52 MiB or the existing single-tile workspace.
    const size_t per_point=7*(size_t(nat)+1)*sizeof(double);
    const int batch=std::min<size_t>(16384,std::max(work,size_t(52)<<20)/per_point);
    const bool defer=!direct && batch>int(max_points);
    if (defer) work=std::max(work,batch*per_point);
    Work<double> energy(defer?h.n:1);
    CHECK(cudaMemset(energy.ptr,0,energy.bytes));
    Work<float> scratch(work/sizeof(float));
    Work<double> output(max_points*17),weighted(max_points),gradient(6*nat);
    const size_t fixed=energy.bytes+points.bytes+shells.bytes+prim.bytes+terms.bytes+offsets.bytes+
        local.bytes+columns.bytes+nuclei.bytes+all.bytes+site.bytes+sample.bytes+pairs.bytes+
        w.bytes+matrix.bytes+scratch.bytes+output.bytes+weighted.bytes+gradient.bytes;
    GlobalMemoryPool::init(policy?-2.:0.,policy==1?need/2:need,
        peak+g.ri+8*(2*nao*nao+size_t(g.aux)*g.aux+3*nat),OrbitalCache::metadata_bound(tiles.size()));
    const auto budget=GlobalMemoryPool::getFreeMemory();
    {
        OrbitalCache cache(basis,tiles);
        size_t saved=0;
        for(size_t i=0;i<tiles.size();i++) saved+=cache.resident(i);
        auto pass=[&](){
            auto begin=std::chrono::steady_clock::now();
            CHECK(cudaMemsetAsync(gradient.ptr,0,gradient.bytes));
            for(size_t i=0;i<tiles.size();i++) {
                const auto &b=tiles[i];
                const float *ao=cache.get(i);
                evaluate_density(handle,b,ao,w.ptr+b.first,columns.ptr+start[i],h.nao,
                                 matrix.ptr,same,scratch.ptr,output.ptr,weighted.ptr);
                accumulate_gradient(handle,b,ao,output.ptr,nuclei.ptr+start[i],grid,same,
                                    scratch.ptr,gradient.ptr,gradient.ptr+3*nat,defer?energy.ptr:nullptr);
            }
            if (defer) for(int a=0;a<h.n;a+=batch) {
                weight_response(grid,a,std::min(batch,h.n-a),energy.ptr+a,
                                gradient.ptr+3*nat,scratch.ptr);
            }
            CHECK(cudaDeviceSynchronize());
            return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
        };
        double cold=pass();
        std::vector<double> result(6*nat),first(6*nat),times;
        CHECK(cudaMemcpy(first.data(),gradient.ptr,gradient.bytes,cudaMemcpyDeviceToHost));
        if (!once) for(int i=0;i<5;i++) times.push_back(pass());
        CHECK(cudaMemcpy(result.data(),gradient.ptr,gradient.bytes,cudaMemcpyDeviceToHost));
        for(size_t i=0;i<result.size();i++) require(std::abs(first[i]-result[i])<1e-10);
        std::sort(times.begin(),times.end());
        f=fopen("gpu_gradient.bin","wb");require(f);
        require(fwrite(result.data(),sizeof(double),result.size(),f)==result.size() && fclose(f)==0);
        printf("saved=%zu/%zu bytes=%zu cold_ms=%.4f warm_ms=%.4f\n",saved,tiles.size(),
               fixed+cache.metadata_bytes()+cache.resident_bytes()+cache.scratch_bytes(),cold,once?0.:times[2]);
    }
    require(GlobalMemoryPool::getFreeMemory()==budget);
    require(cublasDestroy(handle)==CUBLAS_STATUS_SUCCESS);
}

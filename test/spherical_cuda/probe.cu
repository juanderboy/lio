#include "fixture.cuh"
template<class T> struct Buffer {
    T *ptr;
    size_t bytes;
    explicit Buffer(size_t n): bytes(n*sizeof(T)) { CHECK(cudaMalloc(&ptr,bytes)); }
    void upload(const std::vector<T>& host) { CHECK(cudaMemcpy(ptr,host.data(),bytes,cudaMemcpyHostToDevice)); }
    ~Buffer() { CHECK(cudaFree(ptr)); }
};
template<class T, class Compute = T>
void measure(const std::vector<double3> &points, const std::vector<Shell> &shells,
             const std::vector<double2> &prim, const std::vector<int> &offset,
             const std::vector<Term> &terms, const char *file) {
    const int n=points.size(), nao=offset.size()-1;
    std::vector<T> result(size_t(n)*nao*10);
    Buffer<double3> p(n);
    Buffer<Shell> s(shells.size());
    Buffer<double2> a(prim.size());
    Buffer<int> o(offset.size());
    Buffer<Term> t(terms.size());
    // Poison the full output and guard both ends against stray tail writes.
    constexpr int guard = 256;
    Buffer<T> y(result.size()+2*guard);
    CHECK(cudaMemset(y.ptr,0xff,y.bytes));
    size_t free_bytes,total_bytes;
    CHECK(cudaMemGetInfo(&free_bytes,&total_bytes));
    cudaEvent_t start,end;
    CHECK(cudaEventCreate(&start)); CHECK(cudaEventCreate(&end));
    auto begin=[&](){CHECK(cudaEventRecord(start));};
    auto finish=[&](){
        CHECK(cudaEventRecord(end)); CHECK(cudaEventSynchronize(end));
        float ms; CHECK(cudaEventElapsedTime(&ms,start,end)); return ms;
    };
    begin();
    p.upload(points);s.upload(shells);a.upload(prim);o.upload(offset);t.upload(terms);
    float upload=finish();
    const dim3 blocks((n+127)/128,shells.size());
    std::vector<float> times,wall;
    for(int rep=0;rep<22;rep++){
        const auto tic=std::chrono::steady_clock::now();
        begin();
        orbitals<Compute,T><<<blocks,128>>>(p.ptr,n,nao,s.ptr,a.ptr,o.ptr,t.ptr,y.ptr+guard);
        CHECK(cudaGetLastError());
        float ms=finish();
        if(rep>=1) {
            times.push_back(ms);
            wall.push_back(std::chrono::duration<float,std::milli>(
                std::chrono::steady_clock::now()-tic).count());
        }
    }
    std::sort(times.begin(),times.end());
    std::sort(wall.begin(),wall.end());
    begin();
    CHECK(cudaMemcpy(result.data(),y.ptr+guard,result.size()*sizeof(T),cudaMemcpyDeviceToHost));
    float download=finish();
    for(size_t pos : {size_t(0),guard+result.size()}) {
        unsigned char padding[guard*sizeof(T)];
        CHECK(cudaMemcpy(padding,y.ptr+pos,sizeof(padding),cudaMemcpyDeviceToHost));
        for(auto byte : padding) require(byte==0xff);
    }
    printf("launch_and_sync_ms=%.6f ",wall[10]);
    printf("free_device_bytes=%zu guards=ok ", free_bytes);
    printf("%s bytes=%zu H2D_ms=%.6f kernel_min_med_max_ms=%.6f %.6f %.6f D2H_ms=%.6f\n",
           file,p.bytes+s.bytes+a.bytes+o.bytes+t.bytes+y.bytes,upload,times.front(),times[10],times.back(),download);
    CHECK(cudaEventDestroy(start));CHECK(cudaEventDestroy(end));
    FILE *f=fopen(file,"wb");require(f!=nullptr);
    require(fwrite(result.data(),sizeof(T),result.size(),f)==result.size());require(fclose(f)==0);
}
int main(){
    Fixture data("input.bin");
    measure<double>(data.points,data.shells,data.prim,data.offsets,data.terms,"double.bin");
    measure<float,double>(data.points,data.shells,data.prim,data.offsets,data.terms,"rounded.bin");
    measure<float>(data.points,data.shells,data.prim,data.offsets,data.terms,"mixed.bin");
}

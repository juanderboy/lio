#include "spherical.cuh"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>

using namespace spherical;
#define CHECK(op) do { cudaError_t e=(op); if(e!=cudaSuccess){fprintf(stderr,"%s: %s\n",#op,cudaGetErrorString(e)); exit(1);} } while(0)
void require(bool ok) { if(!ok) {fprintf(stderr,"Invalid probe data or I/O error\n"); exit(1);} }
template<class T> void read_data(FILE *f,T *p,size_t n) { require(fread(p,sizeof(T),n,f)==n); }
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
    FILE *f=fopen("input.bin","rb");require(f!=nullptr);
    int hdr[3];read_data(f,hdr,3);
    int n=hdr[0],nao=hdr[1],ns=hdr[2];
    require(n>0 && n<1000000 && nao>0 && nao<65536 && ns>0 && ns<=nao);
    std::vector<double3> points(n);read_data(f,points.data(),n);
    std::vector<Shell> shells;
    std::vector<double2> prim;
    std::vector<int> offsets{0};
    std::vector<Term> terms;
    for(int i=0;i<ns;i++){
        int data[4];read_data(f,data,4);
        int l=data[0],first=data[1],np=data[2],nc=data[3];
        require(l>=0 && l<=3 && np>0 && np<10000 && nc>0 && nc<=nao && first==int(offsets.size())-1);
        int rows=(l+1)*(l+2)/2, width=2*l+1;
        Shell sh{};read_data(f,sh.center,3);sh.l=l;sh.nprim=np;
        std::vector<double> alpha(np),c(np*nc),tr(rows*width);
        std::vector<int3> power(rows);
        read_data(f,alpha.data(),np);read_data(f,c.data(),c.size());
        read_data(f,power.data(),rows);read_data(f,tr.data(),tr.size());
        for(int u=0;u<nc;u++){
            sh.first=first+u*width;sh.prim=prim.size();shells.push_back(sh);
            for(int k=0;k<np;k++) prim.push_back(make_double2(alpha[k],c[u*np+k]));
            for(int m=0;m<width;m++){
                for(int k=0;k<rows;k++){
                    auto e=power[k];double w=tr[m*rows+k];
                    require(e.x>=0 && e.y>=0 && e.z>=0 && e.x+e.y+e.z==l);
                    if(w!=0) terms.push_back(Term{e.x,e.y,e.z,w});
                }
                require(int(terms.size())>offsets.back());offsets.push_back(terms.size());
            }
        }
    }
    require(int(offsets.size())==nao+1 && fgetc(f)==EOF);fclose(f);
    measure<double>(points,shells,prim,offsets,terms,"double.bin");
    measure<float,double>(points,shells,prim,offsets,terms,"rounded.bin");
    measure<float>(points,shells,prim,offsets,terms,"mixed.bin");
}

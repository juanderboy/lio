#pragma once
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

struct GridFixture {
    int nt,aux;
    uint64_t ri;
    std::vector<double> weights,raw;
    std::vector<int> home,map;
    std::vector<TileView> tiles;
    std::vector<std::vector<int>> ids;
    GridFixture(const Fixture &h,const std::string &path) {
        FILE *f=fopen((path+"/grid.bin").c_str(),"rb");require(f);
        const int n=h.n;
        read_data(f,&nt,1);require(nt>1 && nt<=n);
        read_data(f,&aux,1);read_data(f,&ri,1);require(aux>0 && ri>0);
        weights.resize(n);raw.resize(n);
        home.resize(n);map.resize(nt*h.shells.size(),-1);
        read_data(f,weights.data(),n);read_data(f,home.data(),n);read_data(f,raw.data(),n);
        tiles.resize(nt);
        ids.resize(nt);
        int first=0;
        for(int i=0;i<nt;i++) {
            TileView &b=tiles[i];
            read_data(f,&b.first,1);read_data(f,&b.count,1);read_data(f,&b.width,1);
            require(b.first==first && b.count>0 && b.count<=n-first && b.width>=0 && b.width<=h.nao);
            first+=b.count;
            ids[i].resize(b.width);if (b.width) read_data(f,ids[i].data(),b.width);
            map_columns(h.shells,ids[i],map.data()+i*h.shells.size());
        }
        require(first==n && fgetc(f)==EOF);fclose(f);
    }
};

template<class T> struct Work {
    T *ptr;
    size_t bytes;
    explicit Work(size_t count):bytes(count*sizeof(T)){CHECK(cudaMalloc(&ptr,bytes));}
    Work(const Work&)=delete;
    ~Work(){CHECK(cudaFree(ptr));}
};

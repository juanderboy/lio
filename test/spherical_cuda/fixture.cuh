#pragma once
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
struct Fixture {
    int n,nao;
    std::vector<double3> points;
    std::vector<Shell> shells;
    std::vector<double2> prim;
    std::vector<int> offsets{0};
    std::vector<Term> terms;
    explicit Fixture(const char *path) {
        FILE *f=fopen(path,"rb");require(f!=nullptr);
        int hdr[3];read_data(f,hdr,3);
        n=hdr[0]; nao=hdr[1]; int ns=hdr[2];
        require(n>0 && n<1000000 && nao>0 && nao<65536 && ns>0 && ns<=nao);
        points.resize(n);read_data(f,points.data(),n);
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
    }
};

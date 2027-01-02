#pragma once
#include <cuda_runtime.h>

namespace spherical {
struct Term { int x,y,z; double w; };
struct Shell {
    double center[3];
    int first, nprim, prim, l;
};

// Each lane owns one point and reuses the radial contraction across 2l+1
// harmonics. The host supplies LIO's sparse polynomial transform in AO order.
// A term is one monomial, with x,y,z powers and a scale in its fourth slot.
template<class T>
__device__ inline void powers(T x, int a, T &v, T &d, T &dd) {
    v = a == 0 ? T(1) : a == 1 ? x : a == 2 ? x*x : x*x*x;
    d = a == 0 ? T(0) : a == 1 ? T(1) : a == 2 ? 2*x : 3*x*x;
    dd = a < 2 ? T(0) : a == 2 ? T(2) : 6*x;
}

template<class T, class Storage = T>
__device__ inline void evaluate_orbitals(const double3 *__restrict__ points, int n, int nao,
                         const Shell *__restrict__ shells, const double2 *__restrict__ prim,
                         const int *__restrict__ offsets, const Term *__restrict__ terms,
                         Storage *__restrict__ out,
                         const int *__restrict__ local) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n) return;
    const Shell &sh = shells[blockIdx.y];
    const int col = local ? local[blockIdx.y] : sh.first;
    if (col < 0) return;
    const double3 point = points[p];
    const double x = point.x-sh.center[0], y = point.y-sh.center[1], z = point.z-sh.center[2];
    const double rr = x*x+y*y+z*z;
    double f=0, df=0, ddf=0;
    for (int i=0; i<sh.nprim; ++i) {
        const double2 ac=prim[sh.prim+i];
        const double g=ac.y*exp(-rr*ac.x);
        f+=g;
        df-=2*ac.x*g;
        ddf+=4*ac.x*ac.x*g;
    }
    const size_t stride=size_t(n)*nao;
    // For s functions there is no angular derivative. Combine the radial
    // terms before narrowing, especially near zeros of diagonal Hessians.
    if (sh.l==0) {
        const double scale=terms[offsets[sh.first]].w;
        Storage *dst=out+size_t(col)*n+p;
        dst[0]=scale*f;
        dst[stride]=scale*df*x;
        dst[2*stride]=scale*df*y;
        dst[3*stride]=scale*df*z;
        dst[4*stride]=scale*(ddf*x*x+df);
        dst[5*stride]=scale*ddf*x*y;
        dst[6*stride]=scale*ddf*x*z;
        dst[7*stride]=scale*(ddf*y*y+df);
        dst[8*stride]=scale*ddf*y*z;
        dst[9*stride]=scale*(ddf*z*z+df);
        return;
    }
    const T r[3]={T(x),T(y),T(z)};
    for (int m=sh.first; m<sh.first+2*sh.l+1; ++m) {
        T poly=0, grad[3]={}, h[6]={};
        for (int k=offsets[m]; k<offsets[m+1]; ++k) {
            const Term term=terms[k];
            T v[3],d[3],dd[3];
            powers(T(r[0]),int(term.x),v[0],d[0],dd[0]);
            powers(T(r[1]),int(term.y),v[1],d[1],dd[1]);
            powers(T(r[2]),int(term.z),v[2],d[2],dd[2]);
            const T a=T(term.w);
            poly+=a*v[0]*v[1]*v[2];
            #pragma unroll
            for (int i=0; i<3; ++i) {
                const T rest=a*v[(i+1)%3]*v[(i+2)%3];
                grad[i]+=rest*d[i];
                h[i==0 ? 0 : i==1 ? 3 : 5]+=rest*dd[i];
            }
            h[1]+=a*d[0]*d[1]*v[2];
            h[2]+=a*d[0]*v[1]*d[2];
            h[4]+=a*v[0]*d[1]*d[2];
        }
        Storage *dst=out+size_t(col+m-sh.first)*n+p;
        dst[0]=T(f)*poly;
        // Component planes: value, x y z, xx xy xz yy yz zz.
        #pragma unroll
        for (int i=0; i<3; ++i) {
            dst[(i+1)*stride]=T(f)*grad[i]+T(df)*r[i]*poly;
            #pragma unroll
            for (int j=i; j<3; ++j) {
                const int k=(i==0 ? 0 : i==1 ? 2 : 3)+j;
                dst[(k+4)*stride]=T(f)*h[k]+T(df)*(r[i]*grad[j]+r[j]*grad[i])
                    +(T(ddf)*r[i]*r[j]+(i==j ? T(df) : T(0)))*poly;
            }
        }
    }
}

template<class T, class Storage = T>
__global__ void orbitals(const double3 *__restrict__ points, int n, int nao,
                         const Shell *__restrict__ shells, const double2 *__restrict__ prim,
                         const int *__restrict__ offsets, const Term *__restrict__ terms,
                         Storage *__restrict__ out,
                         const int *__restrict__ local = nullptr) {
    evaluate_orbitals<T,Storage>(points,n,nao,shells,prim,offsets,terms,out,local);
}
} // namespace spherical

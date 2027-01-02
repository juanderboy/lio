#pragma once
#include "spherical_cache.cuh"
#include <cublas_v2.h>
#include "../pointxc/pbeCS.h"
#include "../pointxc/pbe_partials.h"

namespace spherical {
// Gather full, symmetric spin matrices in local AO order. No packed-matrix
// factor here: the projection GEMM applies the factor of two exactly once.
static __global__ void gather_spin(int m,int nao,const int *ids,
                                   const double *density,float *local) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    const int j=blockIdx.y*blockDim.y+threadIdx.y;
    if (i>=m || j>=m) return;
    const int s=blockIdx.z;
    local[i+m*(j+s*m)]=density[ids[i]+size_t(nao)*(ids[j]+s*nao)];
}

// As in open_project, W = phi (2 P). Read compact spherical planes and
// preserve the CPU order (rho,x,y,z) for both spins, then partials and F.
template<int channels>
static __global__ void density_pbe(int n,int m,const float *ao,const float *W,
                                   const double *weights,double *out,double *weighted) {
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if (k>=n) return;
    const size_t stride=size_t(n)*m;
    G2G::SpinPoint spin[2]={};
    for (int j=0;j<m;j++) {
        const size_t idx=size_t(n)*j+k;
        #pragma unroll
        for (int s=0;s<channels;s++) {
            const double w=W[idx+s*stride];
            auto &u=spin[s];
            u.r+=0.5*w*ao[idx];
            u.x+=w*ao[idx+stride];
            u.y+=w*ao[idx+2*stride];
            u.z+=w*ao[idx+3*stride];
        }
    }
    if (channels==1) spin[1]=spin[0];
    for (int s=0;s<2;s++) {
        double *p=out+4*(k+s*n);
        const auto &u=spin[s];
        p[0]=u.r; p[1]=u.x; p[2]=u.y; p[3]=u.z;
        spin[s].r=fmax(0.,u.r);
    }
    // shell_pbe_points uses the double PBE cutoff even with mixed AO storage.
    const auto v=G2G::open_partials_cutoff(spin[0],spin[1],1e-18);
    out[16*n+k]=v.energy;
    weighted[k]=v.energy*weights[k];
    for (int s=0;s<2;s++) {
        double *p=out+8*n+4*(k+s*n);
        const auto &d=v.d[s];
        p[0]=weights[k]*d.r; p[1]=weights[k]*d.x;
        p[2]=weights[k]*d.y; p[3]=weights[k]*d.z;
    }
}

// Caller owns a default-stream, host-pointer-mode cuBLAS handle. Workspace
// holds channels*m*(m+n) floats. Output and weighted need 17*n and n doubles.
// Only share projections when both original double matrices are identical.
inline void evaluate_density(cublasHandle_t handle,const TileView &tile,
        const float *ao,const double *weights,const int *ids,int nao,
        const double *density,bool identical,float *work,double *out,double *weighted) {
    const int n=tile.count,m=tile.width,c=identical?1:2;
    dim3 block(16,16),grid((m+15)/16,(m+15)/16,c);
    gather_spin<<<grid,block>>>(m,nao,ids,density,work);
    check_cuda(cudaGetLastError());
    float *W=work+size_t(c)*m*m;
    const float scale=2,zero=0;
    if (cublasSgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,c*m,m,
                    &scale,ao,n,work,m,&zero,W,n)!=CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("Spherical density projection failed");
    if (identical)
        density_pbe<1><<<(n+127)/128,128>>>(n,m,ao,W,weights,out,weighted);
    else
        density_pbe<2><<<(n+127)/128,128>>>(n,m,ao,W,weights,out,weighted);
    check_cuda(cudaGetLastError());
}
} // namespace spherical

#pragma once
#include "spherical_density.cuh"
#include "kernels/rmm_scatter.h"

namespace spherical {
// F1.6d supplies weighted partials in (rho,x,y,z) order per spin.
// Unlike scalar dgmm, the variational PBE factor depends on the AO.
static __global__ void scale_pbe(int n,int m,const float *ao,
                                 const double *partials,float *scaled) {
    const int p=blockIdx.x*blockDim.x+threadIdx.x;
    if (p>=n) return;
    const size_t stride=size_t(n)*m;
    const size_t k=size_t(blockIdx.y)*n+p;
    const double *d=partials+4*(blockIdx.z*n+p);
    double value=0.5*d[0]*ao[k];
    #pragma unroll
    for (int axis=1;axis<=3;axis++) value+=d[axis]*ao[k+axis*stride];
    scaled[k+blockIdx.z*stride]=float(value);
}

// Only upper entries are written. Each thread exclusively reads the
// corresponding lower entry, so symmetrization is safe in place.
static __global__ void prepare_scatter(unsigned count,int m,int nao,const int *ids,
        const unsigned *rows,const unsigned *cols,unsigned *bigs,float *matrix,int spins) {
    const unsigned k=blockIdx.x*blockDim.x+threadIdx.x;
    if (k>=count) return;
    const unsigned i=rows[k],j=cols[k];
    const size_t a=ids[i],b=ids[j];
    const size_t lo=a<b?a:b,hi=a<b?b:a;
    // PointGroup::compute_indexes, upper triangle packed by global row.
    bigs[k]=lo*(2*size_t(nao)-lo-1)/2+hi;
    for (int s=0;s<spins;s++) {
        float *v=matrix+size_t(s)*m*m;
        v[i+j*m]+=v[j+i*m];
    }
}

// All active groups reuse a prefix of the same column-ordered triangle.
struct Triangle {
    const unsigned *rows,*cols;
    unsigned *bigs;
};

// Zero packed once per pass. Only one triangle is needed for identical
// spins. Work reuses the density workspace after its projection is consumed.
inline void accumulate_xc(cublasHandle_t handle,const TileView &tile,
        const float *ao,const double *partials,const int *ids,int nao,
        bool identical,float *work,Triangle map,double *packed) {
    const int n=tile.count,m=tile.width,spins=identical?1:2;
    const unsigned count=unsigned(size_t(m)*(m+1)/2);
    float *matrix=work+size_t(spins)*n*m;
    scale_pbe<<<dim3((n+127)/128,m,spins),128>>>(n,m,ao,partials,work);
    check_cuda(cudaGetLastError());
    const float one=1,zero=0;
    if (cublasSgemm(handle,CUBLAS_OP_T,CUBLAS_OP_N,m,spins*m,n,
                    &one,ao,n,work,n,&zero,matrix,m)!=CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("Spherical XC contraction failed");
    const unsigned blocks=(count+255)/256;
    prepare_scatter<<<blocks,256>>>(count,m,nao,ids,map.rows,map.cols,map.bigs,matrix,spins);
    check_cuda(cudaGetLastError());
    if (identical)
        gpu_scatter_rmm<float><<<blocks,256>>>(matrix,map.bigs,map.rows,map.cols,packed,count,m);
    else
        gpu_scatter_rmm_open<float><<<blocks,256>>>(matrix,matrix+size_t(m)*m,
            map.bigs,map.rows,map.cols,packed,packed+size_t(nao)*(nao+1)/2,count,m);
    check_cuda(cudaGetLastError());
}
} // namespace spherical

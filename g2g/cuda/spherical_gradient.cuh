#pragma once
#include "spherical_density.cuh"

namespace spherical {
#include "kernels/becke_gradient.cuh"

// The spherical PBE partials already contain the quadrature weights.
static __global__ void project_gradient(int n,int m,const float *ao,
                                       const double *partials,float *proj) {
    const int p=blockIdx.x*blockDim.x+threadIdx.x;
    if (p>=n) return;
    const size_t k=size_t(blockIdx.y)*n+p, stride=size_t(n)*m;
    const double *v=partials+4*(p+blockIdx.z*n);
    proj[k+blockIdx.z*stride]=v[1]*ao[k+stride]+v[2]*ao[k+2*stride]+v[3]*ao[k+3*stride];
}

// open_basis with compact spherical Hessians (xx,xy,xz,yy,yz,zz).
// The center and the grid owner receive equal and opposite contributions.
template<int channels>
static __global__ void basis_gradient(int n,int m,const float *ao,const float *W,
        const float *U,const double *partials,const unsigned *atom,
        const GridSample *samples,double *out) {
    int p=blockIdx.x*blockDim.x+threadIdx.x;
    if (p>=n) return;
    const int home=samples[p].home;
    const size_t stride=size_t(n)*m;
    double x=0,y=0,z=0,sx=0,sy=0,sz=0;
    for(int i=0;i<m;i++) {
        if (atom[i]==home) continue;
        const size_t k=size_t(i)*n+p;
        const float *d=ao+k;
        #pragma unroll
        for(int s=0;s<channels;s++) {
            const double *v=partials+4*(p+s*n);
            const size_t j=k+s*stride;
            const double factor=channels==1 ? -2. : -1.;
            const double c=factor*(v[0]*W[j]+U[j]), e=factor*W[j];
            sx+=c*d[stride]+e*(d[4*stride]*v[1]+d[5*stride]*v[2]+d[6*stride]*v[3]);
            sy+=c*d[2*stride]+e*(d[5*stride]*v[1]+d[7*stride]*v[2]+d[8*stride]*v[3]);
            sz+=c*d[3*stride]+e*(d[6*stride]*v[1]+d[8*stride]*v[2]+d[9*stride]*v[3]);
        }
        if (i+1==m || atom[i+1]!=atom[i]) {
            add_xyz(out,atom[i],sx,sy,sz);
            x-=sx;y-=sy;z-=sz;
            sx=sy=sz=0;
        }
    }
    add_xyz(out,home,x,y,z);
}

struct GradientGrid {
    int nat;
    const GridSite *sites;
    const unsigned *centers;
    const PairGeometry *pairs;
    const GridSample *samples;
};

// Bytes for one group, including the input P and W from evaluate_density.
// The Becke kernel reuses the aligned allocation after the basis response.
inline size_t gradient_workspace(const TileView &tile,int nat,bool identical) {
    const size_t m=tile.width,n=tile.count;
    return std::max((identical?1:2)*m*(m+3*n)*sizeof(float),
                    7*(size_t(nat)+1)*n*sizeof(double));
}

// All tiles use the same QM partition. Batching only the weight response
// gives the variable-length pair loops more warps without changing AO tiles.
inline void weight_response(GradientGrid grid,int first,int n,const double *energy,
                            double *weights,float *work) {
    pbe_weights<<<(n+31)/32,32>>>(n,grid.nat,grid.centers,grid.sites,grid.samples+first,
        energy,weights,reinterpret_cast<double*>(work),grid.pairs);
    check_cuda(cudaGetLastError());
}

// Supply a zero-initialized grid-sized buffer to defer the weight response.
// Call immediately after evaluate_density on stream 0, before work is reused.
// Output is dE/dR in Eh/bohr. The two arrays must be zeroed once per pass.
inline void accumulate_gradient(cublasHandle_t handle,const TileView &tile,
        const float *ao,const double *density_output,const unsigned *atom,
        GradientGrid grid,bool identical,float *work,double *basis,double *weights,double *deferred=nullptr) {
    const int n=tile.count,m=tile.width,c=identical?1:2,blocks=(n+127)/128;
    const size_t rect=size_t(n)*m,square=size_t(m)*m;
    const double *partials=density_output+8*n;
    const GridSample *samples=grid.samples+tile.first;
    float *W=work+c*square,*proj=W+c*rect,*U=proj+c*rect;
    project_gradient<<<dim3(blocks,m,c),128>>>(n,m,ao,partials,proj);
    check_cuda(cudaGetLastError());
    const float scale=2,zero=0;
    for (int s=0;s<c;s++) {
        if (cublasSgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,m,m,&scale,
                        proj+s*rect,n,work+s*square,m,&zero,U+s*rect,n)!=CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("Spherical XC gradient projection failed");
    }
    if (identical)
        basis_gradient<1><<<blocks,128>>>(n,m,ao,W,U,partials,atom,samples,basis);
    else
        basis_gradient<2><<<blocks,128>>>(n,m,ao,W,U,partials,atom,samples,basis);
    check_cuda(cudaGetLastError());
    if (deferred)
        check_cuda(cudaMemcpyAsync(deferred+tile.first,density_output+16*n,
                                   size_t(n)*sizeof(double),cudaMemcpyDeviceToDevice));
    else
        weight_response(grid,tile.first,n,density_output+16*n,weights,work);
}
} // namespace spherical

// Restricted PBE derivative of the discrete quadrature, at fixed density matrix.
using Grad4 = vec_type<double,4>;
using AO4 = vec_type<base_scalar_type,4>;
#include "becke_gradient.cuh"

// W = phi * 2P. Project each AO gradient onto grad(rho) before the
// second GEMM, so a single matrix product suffices for all three axes.
__global__ void pbe_project(int pts,int m,int ld,const base_scalar_type *phi,
    const AO4 *grad,const base_scalar_type *W,base_scalar_type *proj,Grad4 *rho){
  int p=blockIdx.x*blockDim.x+threadIdx.x;
  if(p>=pts)return;
  double x=0,y=0,z=0,r=0;
  for(int i=0;i<m;i++){
    int k=i*ld+p; auto d=grad[k]; double w=W[k];
    x+=w*d.x; y+=w*d.y; z+=w*d.z; r+=0.5*w*phi[k];
  }
  rho[p]=Grad4(x,y,z,r);
  for(int i=0;i<m;i++){
    int k=i*ld+p; auto d=grad[k];
    proj[k]=x*d.x+y*d.y+z*d.z;
  }
}

__global__ void pbe_basis(int pts,int m,int ld,const AO4 *grad,const AO4 *hess,
    const base_scalar_type *W,const base_scalar_type *U,const Grad4 *rho,const unsigned *atom,
    const GridSample *samples,double *out,double *energyDensity){
  int p=blockIdx.x*blockDim.x+threadIdx.x;
  if(p>=pts)return;
  auto G=rho[p]; auto s=samples[p];
  energyDensity[p]=0;
  if(G.w<pbe_min)return;
  double F,dr,ds;
  pbe_partials(G.w,G.x*G.x+G.y*G.y+G.z*G.z,F,dr,ds);
  energyDensity[p]=F;
  double x=0,y=0,z=0;
  double sx=0,sy=0,sz=0;
  for(int i=0;i<m;i++){
    if(atom[i]==s.home)continue; // equal and opposite basis and grid motion
    int k=i*ld+p;
    auto d=grad[k],a=hess[2*(p*m+i)],b=hess[2*(p*m+i)+1];
    double c=-s.weight*(dr*W[k]+2*ds*U[k]),e=-s.weight*2*ds*W[k];
    double bx=c*d.x+e*(a.x*G.x+b.x*G.y+b.y*G.z);
    double by=c*d.y+e*(b.x*G.x+a.y*G.y+b.z*G.z);
    double bz=c*d.z+e*(b.y*G.x+b.z*G.y+a.z*G.z);
    sx+=bx;sy+=by;sz+=bz;
    if(i+1==m || atom[i+1]!=atom[i]){
      add_xyz(out,atom[i],sx,sy,sz);
      x-=sx;y-=sy;z-=sz;
      sx=sy=sz=0;
    }
  }
  add_xyz(out,s.home,x,y,z);
}

// W_s = phi * (2 P_s). Project dF/d(grad rho_s) on each AO gradient.
// Both spin channels contribute to a single energy for the weight response.
__global__ void open_project(int pts,int m,int ld,const base_scalar_type *phi,
    const AO4 *grad,const base_scalar_type *W,base_scalar_type *proj,Grad4 *partial,double *F){
  int p=blockIdx.x*blockDim.x+threadIdx.x;
  if(p>=pts)return;
  SpinPoint rho[2]={};
  for(int i=0;i<m;i++){
    int k=i*ld+p;auto d=grad[k];
    for(int s=0;s<2;s++){
      double w=W[k+s*ld*m];
      auto &u=rho[s];
      u.r+=.5*w*phi[k];u.x+=w*d.x;u.y+=w*d.y;u.z+=w*d.z;
    }
  }
  PbeOpen value=open_partials(rho[0],rho[1]);
  F[p]=value.energy;
  for(int s=0;s<2;s++){
    auto v=value.d[s];
    partial[s*pts+p]=Grad4(v.x,v.y,v.z,v.r);
    for(int i=0;i<m;i++){
      int k=i*ld+p;auto d=grad[k];
      proj[k+s*m*ld]=v.x*d.x+v.y*d.y+v.z*d.z;
    }
  }
}

__global__ void open_basis(int pts,int m,int ld,bool gemm,const AO4 *grad,
    const AO4 *hess,const base_scalar_type *W,const base_scalar_type *U,const Grad4 *partial,
    const unsigned *atom,const GridSample *samples,double *out){
  int p=blockIdx.x*blockDim.x+threadIdx.x;
  if(p>=pts)return;
  auto sample=samples[p];
  double x=0,y=0,z=0,sx=0,sy=0,sz=0;
  for(int i=0;i<m;i++){
    if(atom[i]==sample.home)continue;
    int k=i*ld+p;
    int hi=gemm?2*i*ld+p:2*(p*m+i);
    auto d=grad[k],a=hess[hi],b=hess[hi+(gemm?ld:1)];
    for(int s=0;s<2;s++){
      auto v=partial[p+s*pts];int j=k+s*m*ld;
      double c=-sample.weight*(v.w*W[j]+U[j]),e=-sample.weight*W[j];
      sx+=c*d.x+e*(a.x*v.x+b.x*v.y+b.y*v.z);
      sy+=c*d.y+e*(b.x*v.x+a.y*v.y+b.z*v.z);
      sz+=c*d.z+e*(b.y*v.x+b.z*v.y+a.z*v.z);
    }
    if(i+1==m || atom[i+1]!=atom[i]){
      add_xyz(out,atom[i],sx,sy,sz);
      x-=sx;y-=sy;z-=sz;sx=sy=sz=0;
    }
  }
  add_xyz(out,sample.home,x,y,z);
}

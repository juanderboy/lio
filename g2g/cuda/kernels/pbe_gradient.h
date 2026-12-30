// Restricted PBE derivative of the discrete quadrature, at fixed density matrix.
using Grad4 = vec_type<double,4>;
using AO4 = vec_type<base_scalar_type,4>;
struct GridSite { double x,y,z,rm; int atom; };
struct GridSample { double x,y,z,weight,raw; int home; };

__device__ inline void add_xyz(double *out,int a,double x,double y,double z){
  // Combine contributions only when every lane targets the same nucleus.
  // Partial warps and mixed atom indices use the direct scatter.
  unsigned mask=__activemask();
  if(mask==0xffffffffu){
    int first=__shfl_sync(mask,a,0);
    if(__all_sync(mask,a==first)){
      for(int step=16;step;step>>=1){
        x+=__shfl_down_sync(mask,x,step);
        y+=__shfl_down_sync(mask,y,step);
        z+=__shfl_down_sync(mask,z,step);
      }
      if(threadIdx.x%32)return;
    }
  }
  atomicAdd(out+3*a,x); atomicAdd(out+3*a+1,y); atomicAdd(out+3*a+2,z);
}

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

__device__ inline double site_radius(GridSample p,GridSite a){
  double x=p.x-a.x,y=p.y-a.y,z=p.z-a.z;
  return sqrt(x*x+y*y+z*z);
}
struct SwitchTerm {double value,slope,mu,inv;};
struct PairGeometry {double inv,c;};
__device__ inline PairGeometry pair_geometry(GridSite a,GridSite b){
  double x=a.x-b.x,y=a.y-b.y,z=a.z-b.z;
  double q=a.rm/b.rm; q=(q-1)/(q+1);
  return {1/sqrt(x*x+y*y+z*z),q/(q*q-1)};
}
__global__ void prepare_pairs(int n,const unsigned *local,const GridSite *sites,PairGeometry *pairs){
  int i=blockIdx.x*blockDim.x+threadIdx.x,j=blockIdx.y*blockDim.y+threadIdx.y;
  if(i<n && j<n && i!=j)pairs[i*n+j]=pair_geometry(sites[local[i]],sites[local[j]]);
}
__device__ inline SwitchTerm cell_switch(PairGeometry pair,double ra,double rb){
  double inv=pair.inv,mu=(ra-rb)*inv,c=pair.c;
  double u=mu+c*(1-mu*mu),du=1-2*c*mu;
  for(int l=0;l<3;l++){du*=1.5*(1-u*u);u=1.5*u-.5*(u*u*u);}
  return {.5*(1-u),-.5*du*inv,mu,inv};
}
// Last candidate is the home atom when absent from the active list.
// Only local atoms enter the normalization, as in LIO's energy.
__global__ void pbe_weights(int pts,int n,const unsigned *local,const GridSite *sites,
    const GridSample *samples,const double *F,double *out,double *tmp,const PairGeometry *pairs){
  const int k=blockIdx.x*blockDim.x+threadIdx.x;
  if(k>=pts || F[k]==0)return;
  const auto p=samples[k];
  // Reuse the AO workspace after open_basis/pbe_basis. Consecutive lanes
  // access consecutive points. One extra slot holds a nonlocal home atom.
  const size_t plane=size_t(n+1)*pts;
  auto *products=tmp+k;
  auto *dx=products+plane,*dy=dx+plane,*dz=dy+plane;
  auto *radii=dz+plane,*dr=radii+plane,*excluded=dr+plane;
  for(int i=0;i<n;i++)radii[i*pts]=site_radius(p,sites[local[i]]);
  radii[n*pts]=site_radius(p,sites[p.home]);
  double total=0,home=0;
  bool found=false;
  for(int i=0;i<=n;i++){
    if(i==n && found)break;
    auto a=sites[i<n?local[i]:p.home];
    if(i<n && a.atom==p.home)found=true;
    double ra=radii[i*pts],product=1;
    // A rounded zero can have a nonzero slope. Keep the product of
    // all remaining factors for that derivative. Two exact zeros
    // make every first derivative vanish, including at a nonlocal home.
    bool has_zero=false;
    for(int j=0;j<n;j++)if(i!=j){
      auto b=sites[local[j]];
      double value=cell_switch(i<n?pairs[i*n+j]:pair_geometry(a,b),ra,radii[j*pts]).value;
      if(value==0){
        if(has_zero){product=0;break;}
        has_zero=true;
      }else product*=value;
    }
    excluded[i*pts]=product;
    if(has_zero)product=0;
    products[i*pts]=product;
    dr[i*pts]=dx[i*pts]=dy[i*pts]=dz[i*pts]=0;
    if(i<n)total+=product;
    if(a.atom==p.home)home=product;
  }
  if(total==0)return;
  for(int i=0;i<n+int(!found);i++){
    auto a=sites[i<n?local[i]:p.home];
    const double factor=p.raw*F[k]/total*((a.atom==p.home)-(i<n?home/total:0));
    if(factor==0 || excluded[i*pts]==0)continue;
    double ra=radii[i*pts],product=products[i*pts];
    double x=0,y=0,z=0,r=0;
    for(int j=0;j<n;j++)if(i!=j){
      auto b=sites[local[j]]; double rb=radii[j*pts];
      auto t=cell_switch(i<n?pairs[i*n+j]:pair_geometry(a,b),ra,rb);
      if(t.slope==0 || (product==0 && t.value!=0))continue;
      // The nonzero switch is half of 1-u, so its reciprocal fits
      // in double precision even for u immediately below one.
      double other=t.value==0?excluded[i*pts]:product*__drcp_rn(t.value);
      double c=factor*other*t.slope;
      if(c==0)continue;
      // Separate the radial coefficients from the pair displacement.
      // Apply each site's unit vector once after summing over pairs.
      double u=c*t.mu*t.inv;
      double xx=u*(a.x-b.x),yy=u*(a.y-b.y),zz=u*(a.z-b.z);
      x-=xx;y-=yy;z-=zz;r-=c;
      dx[j*pts]+=xx;dy[j*pts]+=yy;dz[j*pts]+=zz;dr[j*pts]+=c;
    }
    dr[i*pts]+=r;
    dx[i*pts]+=x;dy[i*pts]+=y;dz[i*pts]+=z;
  }
  double x=0,y=0,z=0;
  for(int i=0;i<n;i++){
    if(local[i]==p.home)continue;
    double a=dx[i*pts],b=dy[i*pts],c=dz[i*pts];
    auto site=sites[local[i]];
    double scale=radii[i*pts]>0 ? dr[i*pts]/radii[i*pts] : 0;
    a+=scale*(p.x-site.x);b+=scale*(p.y-site.y);c+=scale*(p.z-site.z);
    add_xyz(out,local[i],a,b,c);
    x-=a;y-=b;z-=c;
  }
  add_xyz(out,p.home,x,y,z);
}

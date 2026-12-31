#pragma once
// Included after calc_ggaOS.h. Derivatives of energy per volume at fixed
// spin gradients. grad_s = dF/d(grad rho_s) includes the mixed invariant.
namespace G2G {
constexpr double pbe_min = FULL_DOUBLE ? 1e-18 : 1e-12;
inline bool use_discrete_pbe() {
  const char *flag = getenv("LIO_PBE_GRAD");
  return (!flag || (flag[0] == '1' && flag[1] == 0)) &&
         fortran_vars.iexch == 9 &&
         !fortran_vars.use_libxc && fortran_vars.fexc==1.0;
}
__host__ __device__ inline void pbe_partials(double r,double sigma,double &F,double &dr,double &ds){
   using scalar_type=double;
   double kf=cbrt(CLOSEDPBE_PI32)*cbrt(r);
   F=dr=ds=0;
   if(r*r>pbe_min){
    double den=4*kf*kf*r*r,s=sigma/den,X=CLOSEDPBE_AX*cbrt(r),q=1+CLOSEDPBE_UL*s;
    double fx=1+CLOSEDPBE_UK-CLOSEDPBE_UK/q,fp=CLOSEDPBE_UK*CLOSEDPBE_UL/(q*q);
    F=r*X*fx;dr=X*(4*fx-8*s*fp)/3;ds=r*X*fp/den;
   }
   if(r>=pbe_min*1e6){
    double rs=cbrt(3/(4*M_PI*r)),ec,er;gcorc1(sqrt(rs),ec,er);
    double beta=CLOSEDPBE_BETA,D=CLOSEDPBE_DELTA,q=exp(-ec*CLOSEDPBE_GAMMAINV),B=D/(q-1);
    double den=16*kf/M_PI*r*r,t=sigma/den,A=1+B*t,C=A+B*B*t*t,L=(C+D*A*t)*C;
    double H=beta/D*log(1+D*A*t/C),Ht=beta*(1+2*B*t)/L,HB=-beta*B*t*t*t*(2+B*t)/L;
    F+=r*(ec+H);dr+=ec+H-(1+HB*B*CLOSEDPBE_GAMMAINV*q/(q-1))*rs*er/3-7*t*Ht/3;ds+=r*Ht/den;
   }
}


struct SpinPoint { double x,y,z,r; };
__host__ __device__ inline SpinPoint closed_partial(SpinPoint u,double &energy){
  double dr,ds;
  energy=0;
  if(u.r<pbe_min)return {};
  pbe_partials(u.r,u.x*u.x+u.y*u.y+u.z*u.z,energy,dr,ds);
  return {2*ds*u.x,2*ds*u.y,2*ds*u.z,dr};
}
struct PbeOpen { SpinPoint d[2]; double energy; };
__host__ __device__ inline PbeOpen open_partials(SpinPoint a,SpinPoint b){
  PbeOpen out={};
  if(a.r<=pbe_min && b.r<=pbe_min)return out;
  const double pi=3.14159265358979323846f,k0=cbrt(double(29.6088132032680758565f));
  const double ax=-0.73855876638202240588f,uk=0.804f,ul=0.273028573090195f;
  // Exchange spin scaling. Each channel contributes half of Ex[2 rho_s].
  for(int s=0;s<2;s++){
    SpinPoint u=s?b:a;
    if(2*u.r<=pbe_min)continue;
    double q=cbrt(2*u.r),k=k0*q,den=4*k*k*u.r*u.r;
    double t=(u.x*u.x+u.y*u.y+u.z*u.z)/den;
    double p=1+ul*t,fx=1+uk-uk/p,fp=uk*ul/(p*p);
    out.energy+=u.r*ax*q*fx;
    double c=2*u.r*ax*q*fp/den;
    out.d[s]={c*u.x,c*u.y,c*u.z,ax*q*(4*fx-8*t*fp)/3};
  }
  double r=a.r+b.r;
  if(r<pbe_min*1e5)return out;
  const double z=(a.r-b.r)/r,up=1+z,dn=1-z;
  const double z2=z*z,z4=z2*z2,gam=0.5198420997897464,fzz=8/(9*gam);
  double cu=cbrt(up),cd=cbrt(dn),phi=(cu*cu+cd*cd)/2;
  // At full polarization the empty spin channel has no density response.
  double phiz=((cu==0?0:1/cu)-(cd==0?0:1/cd))/3;
  double k=k0*cbrt(r),rs=cbrt(9*pi/4)/k;
  double eu,eur,ep,epr,al,alr;
  gcorc1(sqrt(rs),eu,eur);gcorc2(sqrt(rs),ep,epr);gcorc3(sqrt(rs),al,alr);
  double f=(up*cu+dn*cd-2)/gam,fz=4*(cu-cd)/(3*gam);
  double e=eu+f*(z4*(ep-eu)-(1-z4)*al/fzz);
  double er=eur+f*(z4*(epr-eur)-(1-z4)*alr/fzz);
  double ez=fz*(z4*(ep-eu)-(1-z4)*al/fzz)+4*z*z2*f*(ep-eu+al/fzz);
  double x=a.x+b.x,y=a.y+b.y,w=a.z+b.z;
  double den=16*k/pi*phi*phi*r*r,t=(x*x+y*y+w*w)/den;
  const double gamma=0.031090690869654895f,beta=0.06672455060314922f,D=beta/gamma;
  double g=gamma*phi*phi*phi,q=exp(-e/g),B=D/(q-1);
  double A=1+B*t,C=A+B*B*t*t,L=C*(C+D*A*t);
  double H=g*log(1+D*A*t/C);
  double Ht=g*D*(1+2*B*t)/L,HB=-g*D*B*t*t*t*(2+B*t)/L;
  double He=HB*B*q/((q-1)*g);
  double common=e+H-(1+He)*rs*er/3-7*t*Ht/3;
  double spin=(1+He)*ez+(3*(H-He*e)-2*t*Ht)*phiz/phi;
  out.energy+=r*(e+H);
  double c=2*r*Ht/den;
  for(int s=0;s<2;s++){
    auto &d=out.d[s];
    d.x+=c*x;d.y+=c*y;d.z+=c*w;
    d.r+=common+((s?-1:1)-z)*spin;
  }
  return out;
}
}

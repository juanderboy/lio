// Included inside G2G after the PBE partial derivatives.
// W = 2 P phi. Project dF/d(grad rho) onto AO derivatives before the
// second contraction. Subtract the center response at the moving point.
static void cpu_pbe_gradient(PointGroupCPU<base_scalar_type>& group,
    const HostMatrix<base_scalar_type>& alpha_matrix,
    const HostMatrix<base_scalar_type>* beta_matrix, HostMatrix<double>& force_result) {
    const uint group_m=group.total_functions();
    const int npoints=group.points.size();
    struct Site {double x[3],e[3],r;};
    struct PairTerm {double mu,D,S,partial;};
    std::vector<unsigned> L;
    std::vector<Site> sites;
    std::vector<PairTerm> terms;
    const int spins=beta_matrix?2:1;
    auto &v=fortran_vars;

    std::vector<double> weights(3*v.atoms),W(2*group_m),proj(group_m);
    for(int point=0;point<npoints;point++){
      auto &p=group.points[point];
      int h=p.atom;
      SpinPoint rho[2]={};
      for(int s=0;s<spins;s++){
        auto &P=s?*beta_matrix:alpha_matrix;
        auto &u=rho[s];
        for(uint i=0;i<group_m;i++){
          double w=0;
          for(uint j=0;j<group_m;j++)w+=P(i,j)*(i==j?2:1)*group.function_values(j,point);
          W[s*group_m+i]=w;
          u.r+=.5*w*group.function_values(i,point);
          u.x+=w*group.gX(i,point);u.y+=w*group.gY(i,point);u.z+=w*group.gZ(i,point);
        }
      }
      PbeOpen derivatives={};
      if(beta_matrix) derivatives=open_partials(rho[0],rho[1]);
      else derivatives.d[0]=closed_partial(rho[0],derivatives.energy);
      double F=derivatives.energy;
      for(int s=0;s<spins;s++){
        auto &P=s?*beta_matrix:alpha_matrix;
        auto d=derivatives.d[s];
        for(uint i=0;i<group_m;i++)proj[i]=d.x*group.gX(i,point)+d.y*group.gY(i,point)+d.z*group.gZ(i,point);
        for(uint i=0;i<group_m;i++){
          int atom=group.local2global_nuc[group.func2local_nuc(i)];
          if(atom==h)continue;
          double w=W[s*group_m+i],u=0;
          for(uint j=0;j<group_m;j++)u+=P(i,j)*(i==j?2:1)*proj[j];
          double c=-p.weight*(d.r*w+u),e=-p.weight*w;
          double b[3]={
            c*group.gX(i,point)+e*(d.x*group.hPX(i,point)+d.y*group.hIX(i,point)+d.z*group.hIY(i,point)),
            c*group.gY(i,point)+e*(d.x*group.hIX(i,point)+d.y*group.hPY(i,point)+d.z*group.hIZ(i,point)),
            c*group.gZ(i,point)+e*(d.x*group.hIY(i,point)+d.y*group.hIZ(i,point)+d.z*group.hPZ(i,point))};
          for(int k=0;k<3;k++){force_result(atom,k)+=b[k];force_result(h,k)-=b[k];}
        }
      }
      // Differentiate normalized local Becke products, including moving point.
      L=group.local2global_nuc;
      int N=L.size();
      if(!group.has_nucleii(h))L.push_back(h);
      sites.resize(L.size());
      for(unsigned i=0;i<L.size();i++){
       auto R=v.atom_positions(L[i]);
       auto &s=sites[i];
       s.x[0]=p.position.x-R.x;s.x[1]=p.position.y-R.y;s.x[2]=p.position.z-R.z;
       s.r=sqrt(s.x[0]*s.x[0]+s.x[1]*s.x[1]+s.x[2]*s.x[2]);
       if(!s.r)throw std::runtime_error("PBE partition undefined at a nucleus");
       for(int k=0;k<3;k++)s.e[k]=s.x[k]/s.r;
      }
      terms.resize(L.size()*N);
      double T=0,home=0;
      for(unsigned i=0;i<L.size();i++){
       double prod=1;
       auto &a=sites[i];
       for(int j=0;j<N;j++)if(i!=j){
        auto &b=sites[j];auto &z=terms[i*N+j];
        double dd=0;
        for(int k=0;k<3;k++){double d=b.x[k]-a.x[k];dd+=d*d;}
        z.D=sqrt(dd); z.mu=(a.r-b.r)/z.D;
        double x=v.rm(L[i])/v.rm(L[j]);x=(x-1)/(x+1);
        double c=x/(x*x-1),u=z.mu+c*(1-z.mu*z.mu),du=1-2*c*z.mu;
        for(int k=0;k<3;k++){du*=1.5*(1-u*u);u=1.5*u-.5*(u*u*u);}
        z.S=.5*(1-u);z.partial=-.5*prod*du/z.D;prod*=z.S;
       }
       if(i<N)T+=prod;
       if(L[i]==h)home=prod;
       double suffix=1;
       for(int j=N-1;j>=0;j--)if(i!=j){
        auto &z=terms[i*N+j];z.partial*=suffix;suffix*=z.S;
       }
      }
      if(T==0)continue;
      double dt=M_PI/(1+v.shells(h)),theta=dt*(1+p.shell),cosine=cos(theta),rm=v.rm(h),rad=rm*(1+cosine)/(1-cosine);
      double raw=dt*fabs(sin(theta))*rad*rad*rm*2/((1-cosine)*(1-cosine))*v.wang(p.point);
      for(unsigned i=0;i<L.size();i++)for(int j=0;j<N;j++)if(i!=j){
       auto &a=sites[i],&b=sites[j];auto &z=terms[i*N+j];
       double coef=raw*F/T*((L[i]==h)-(i<N?home/T:0))*z.partial;
       for(int k=0;k<3;k++){
        double d=z.mu*(b.x[k]-a.x[k])/z.D;
        weights[3*L[i]+k]-=coef*(a.e[k]+d);
        weights[3*L[j]+k]+=coef*(b.e[k]+d);
        weights[3*h+k]+=coef*(a.e[k]-b.e[k]);
       }
      }
    }
    for(uint i=0;i<v.atoms;i++)for(int k=0;k<3;k++)force_result(i,k)+=weights[3*i+k];
}

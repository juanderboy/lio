// Shared geometry, scratch allocation and Becke response for both spin modes.
// Called after the local density matrices and AO derivatives are available.
static void cuda_pbe_gradient(PointGroupGPU<base_scalar_type>& group,
    GpuDeviceScratch<base_scalar_type>& scratch, bool open, bool use_gemm_density,
    HostMatrix<double>& fort_forces_ms) {
    using scalar_type=base_scalar_type;
    const uint group_m=group.total_functions();
    const uint rmm_width=COALESCED_DIMENSION(group_m);
    auto &rdm_local_dev_a=group.rdm_local_dev_a_cached;
    auto &v=fortran_vars;
    const int pts=group.number_of_points,ld=COALESCED_DIMENSION(pts);
    const int m=group_m,n=group.total_nucleii(),blocks=(pts+127)/128;
    std::vector<GridSite> sites(v.atoms);
    std::vector<GridSample> samples(pts);
    HostMatrixUInt atom(m),local(n);
    for(int i=0;i<v.atoms;i++){
      auto a=v.atom_positions(i);
      sites[i]={a.x,a.y,a.z,v.rm(i),i};
    }
    for(int i=0;i<n;i++)local(i)=group.local2global_nuc[i];
    for(int i=0;i<m;i++)atom(i)=local(group.func2local_nuc(i));
    // Grid points are normally consecutive within an atomic shell.
    // Keep the radial factor local to this group and preserve double
    // precision even when the final Becke weights are stored as floats.
    int last_atom=-1;
    uint last_shell=0;
    double radial=0;
    for(int i=0;i<pts;i++){
      const auto &p=group.points[i];
      const int h=p.atom;
      if(h!=last_atom || p.shell!=last_shell){
        const double dt=M_PI/(1+v.shells(h)),theta=dt*(1+p.shell),c=cos(theta);
        const double rm=v.rm(h),r=rm*(1+c)/(1-c);
        radial=dt*fabs(sin(theta))*r*r*rm*2/((1-c)*(1-c));
        last_atom=h;
        last_shell=p.shell;
      }
      const double raw=radial*v.wang(p.point);
      samples[i]={p.position.x,p.position.y,p.position.z,p.weight,raw,h};
    }
    // Pack all geometry and mappings in a single transfer. Both structs
    // are double-aligned. The trailing index arrays only need uint alignment.
    const size_t sb=sites.size()*sizeof(GridSite),pb=samples.size()*sizeof(GridSample);
    const size_t bytes=sb+pb+sizeof(uint)*(m+n);
    auto &host=scratch.pbe_host;
    host.resize(bytes);
    memcpy(host.data(),sites.data(),sb);
    memcpy(host.data()+sb,samples.data(),pb);
    memcpy(host.data()+sb+pb,atom.data,m*sizeof(uint));
    memcpy(host.data()+sb+pb+m*sizeof(uint),local.data,n*sizeof(uint));
    ensure_scratch_elems(scratch.pbe_input,(bytes+7)/8);
    auto *buf=reinterpret_cast<unsigned char*>(scratch.pbe_input.data);
    CUDA_CHECK(cudaMemcpy(buf,host.data(),bytes,cudaMemcpyHostToDevice));
    auto *sites_d=reinterpret_cast<GridSite*>(buf);
    auto *samples_d=reinterpret_cast<GridSample*>(buf+sb);
    auto *atom_d=reinterpret_cast<uint*>(buf+sb+pb);
    auto *local_d=atom_d+m;
    const size_t square=size_t(m)*m,rect=size_t(ld)*m;
    // Product, Cartesian response (3), radius, radial response and
    // product excluding a single zero. Pair geometry follows these planes.
    const size_t weight_bytes=size_t(7)*(n+1)*pts*sizeof(double);
    const size_t weight_slots=(weight_bytes+size_t(n)*n*sizeof(PairGeometry))/sizeof(scalar_type);
    ensure_scratch_elems(scratch.pbe_output,pts+3*v.atoms);
    auto *F=scratch.pbe_output.data,*out=F+pts;
    CUDA_CHECK(cudaMemsetAsync(out,0,3*v.atoms*sizeof(double),0));
    if(open){
      const size_t extra=use_gemm_density?0:2*square;
      ensure_scratch_elems(scratch.pbe_work,std::max(weight_slots,extra+6*rect));
      ensure_scratch_elems(scratch.pbe_rho,2*pts);
      auto *bufP=scratch.pbe_work.data,*W=bufP+extra,*proj=W+2*rect,*U=proj+2*rect;
      auto *partial=scratch.pbe_rho.data;
      if(!use_gemm_density){
        for(int s=0;s<2;s++){
          auto *src=s?group.rdm_local_dev_b_cached.data:rdm_local_dev_a.data;
          gpu_build_rdm_doubled_diag<scalar_type><<<dim3((m+15)/16,(m+15)/16),dim3(16,16)>>>(
            src,bufP+s*square,m,rmm_width);
        }
      }
      const scalar_type scale=use_gemm_density?2.:1.,zero=0.;
      int stride=use_gemm_density?rmm_width:m;
      auto *P=use_gemm_density?rdm_local_dev_a.data:bufP;
      cublas_gemm(get_cublas_handle(),CUBLAS_OP_N,CUBLAS_OP_N,pts,2*m,m,&scale,
                  group.function_values.data,ld,P,stride,&zero,W,ld);
      open_project<<<blocks,128>>>(pts,m,ld,group.function_values.data,group.gradient_values.data,W,proj,partial,F);
      cudaAssertNoError("open_project");
      for(int s=0;s<2;s++)
        cublas_gemm(get_cublas_handle(),CUBLAS_OP_N,CUBLAS_OP_N,pts,m,m,&scale,
                    proj+s*rect,ld,P+s*stride*m,stride,&zero,U+s*rect,ld);
      open_basis<<<blocks,128>>>(pts,m,ld,use_gemm_density,group.gradient_values.data,group.hessian_values_transposed.data,
            W,U,partial,atom_d,samples_d,out);
      cudaAssertNoError("open_basis");
    } else {
      ensure_scratch_elems(scratch.pbe_work,std::max(weight_slots,square+3*rect));
      ensure_scratch_elems(scratch.pbe_rho,pts);
      auto *P=scratch.pbe_work.data,*W=P+square,*proj=W+rect,*U=proj+rect;
      auto *rho=scratch.pbe_rho.data;
      gpu_build_rdm_doubled_diag<scalar_type><<<dim3((m+15)/16,(m+15)/16),dim3(16,16)>>>(
            rdm_local_dev_a.data,P,m,rmm_width);
      const scalar_type one=1,zero=0;
      cublas_gemm(get_cublas_handle(),CUBLAS_OP_N,CUBLAS_OP_N,pts,m,m,&one,
                  group.function_values.data,ld,P,m,&zero,W,ld);
      pbe_project<<<blocks,128>>>(pts,m,ld,group.function_values.data,group.gradient_values.data,W,proj,rho);
      cudaAssertNoError("pbe_project");
      cublas_gemm(get_cublas_handle(),CUBLAS_OP_N,CUBLAS_OP_N,pts,m,m,&one,
                  proj,ld,P,m,&zero,U,ld);
      pbe_basis<<<blocks,128>>>(pts,m,ld,group.gradient_values.data,group.hessian_values_transposed.data,
            W,U,rho,atom_d,samples_d,out,F);
      cudaAssertNoError("pbe_basis");
    }
    auto *pairs=reinterpret_cast<PairGeometry*>(reinterpret_cast<unsigned char*>(scratch.pbe_work.data)+weight_bytes);
    prepare_pairs<<<dim3((n+15)/16,(n+15)/16),dim3(16,16)>>>(n,local_d,sites_d,pairs);
    cudaAssertNoError("prepare_pairs");
    // One warp per block gives the scheduler finer granularity for
    // variable-length pair loops. Other gradient kernels keep 128 threads.
    constexpr int weight_threads=32;
    pbe_weights<<<(pts+weight_threads-1)/weight_threads,weight_threads>>>(pts,n,local_d,sites_d,samples_d,F,out,
        reinterpret_cast<double*>(scratch.pbe_work.data),pairs);
    cudaAssertNoError("pbe_weights");
    HostMatrix<double> result(3*v.atoms);
    CUDA_CHECK(cudaMemcpy(result.data,out,3*v.atoms*sizeof(double),cudaMemcpyDeviceToHost));
    for(int i=0;i<v.atoms;i++)for(int j=0;j<3;j++)
      fort_forces_ms(i,j)+=result(3*i+j);
}

! Opt-in LIOsolo single points. Do not expand real harmonics into the
! historical Cartesian s/p/d arrays or initialise the Cartesian G2G driver.
module spherical_cpu
   use iso_c_binding, only: c_signed_char
   use ieee_arithmetic, only: ieee_is_finite
   use shell_model, only: dp,shell,memo_cache,enumerate,native_grid,grid_values, &
                          integrals,plan_memo,build_packed,packed_j,diagonalize
   use shell_solver, only: xc
   use typedef_operator, only: operator
   use typedef_cumat, only: cumat_r
   use converger_subs, only: converger_init,converger_setup,scf_update_spin,converger_finalise, &
                              scf_accept_density
   use packed_storage_interface, only: sprepack,spunpack_rho
   use initial_guess_subs, only: initial_guess_1e
   use converger_data, only: nmax,told,etold,ndiis
   use garcha_mod, only: natom,nsol,iz,r,open,nunp,charge,iexch,igrid,igrid2,writeforces
   implicit none
   private
   public :: spherical_energy
contains
   subroutine spherical_energy(input,coords,basis)
      use basis_subs, only: inspect_basis,molecular_shells
      use basis_data, only: rmax,rmaxs
      use lio_interface, only: read_coords
      character(20), intent(in) :: input,coords
      character(*), intent(in) :: basis
      type(molecular_shells) :: model
      type(shell), allocatable :: orb(:),aux(:)
      type(memo_cache) :: cache
      integer :: unit,stat,n,m,i,j,ne,occ(2),ng,ndyn_steps,edyn_steps
      integer(8) :: bytes
      logical :: shell_screen,exists
      real(dp) :: enuc,dist
      real(dp), allocatable :: xyz(:,:),s(:,:),t(:,:),v(:,:),metric(:,:),empty(:,:,:),points(:,:),weights(:)
      integer(c_signed_char), allocatable :: mask(:,:)
      ! Strict subset until every option has a spherical implementation.
      namelist /lio/ natom,nsol,charge,open,nunp,iexch,igrid,igrid2,nmax,ndiis,told,etold,rmax,rmaxs, &
                     writeforces,shell_screen
      namelist /lionml/ ndyn_steps,edyn_steps
      shell_screen=.false.
      natom=0
      nsol=0
      told=1.d-7
      ! Mixed MEMO contractions can fluctuate by several 1e-8 Eh.
      etold=1.d-7
      ndyn_steps=0
      edyn_steps=0
      open(newunit=unit,file=input,status="old",action="read")
      read(unit,nml=lio,iostat=stat)
      if (stat/=0) error stop "invalid or unsupported spherical &lio option"
      read(unit,nml=lionml,iostat=stat)
      close(unit)
      if (stat>0.or.ndyn_steps/=0.or.edyn_steps/=0.or.writeforces.or.nsol/=0) &
         error stop "spherical CPU supports isolated energies only"
      if (iexch/=9.or.igrid/=3.or.igrid2/=3) error stop "spherical CPU requires PBE and grid 3/3"
      if (natom<1.or.nunp<0.or.(.not.open.and.nunp/=0)) error stop "invalid spherical spin or atom count"
      if (.not.all(ieee_is_finite([told,etold,rmax,rmaxs])).or.min(told,etold,rmax)<=0.or. &
          rmaxs<0.or.rmaxs>rmax.or.nmax<2.or.ndiis<2) error stop "invalid spherical SCF settings"
      inquire(file=coords,exist=exists)
      if (.not.exists) error stop "missing coordinates"
      call read_coords(coords)
      xyz=transpose(r)
      if (.not.all(ieee_is_finite(xyz))) error stop "invalid coordinates"
      call inspect_basis(basis,"",.false.,iz,model,stat)
      if (stat/=0) error stop "invalid spherical basis"
      n=model%orbital%nsph
      m=model%auxiliary%nsph
      ne=sum(iz)-charge
      if (ne<1.or.nunp>ne.or.mod(ne-nunp,2)/=0.or.ne+nunp>2*n) error stop "invalid electron count"
      occ=[(ne+nunp)/2,(ne-nunp)/2]
      print *, "Spherical CPU PBE: orbitals, auxiliaries, alpha, beta",n,m,occ
      enuc=0
      do i=1,natom
         do j=1,i-1
            dist=norm2(xyz(:,i)-xyz(:,j))
            if (dist<1.d-10) error stop "coincident nuclei"
            enuc=enuc+iz(i)*iz(j)/dist
         enddo
      enddo
      if (n>46340) error stop "packed index overflow"
      if (8.d0*m*m>1024.d0**3) error stop "spherical auxiliary metric exceeds 1 GiB"
      call enumerate(model%orbital,iz,xyz,orb)
      call enumerate(model%auxiliary,iz,xyz,aux)
      call plan_memo(orb,m,.true.,cache,bytes)
      if (bytes>4_8*1024**3) error stop "spherical MEMO tables exceed 4 GiB"
      call native_grid(orb,iz,xyz,shell_screen,points,weights,mask,ng)
      allocate(s(n,n),t(n,n),v(n,n),metric(m,m),empty(0,0,0))
      call integrals(orb,aux,xyz,iz,s,t,v,empty,metric)
      call build_packed(orb,aux,cache)
      call iterate(orb,cache,metric,s,t+v,enuc,occ,points(:,:ng),weights(:ng),mask(:,:ng))
   end subroutine

   subroutine iterate(orb,cache,metric,s,h,enuc,occ,points,weights,mask)
      type(shell), intent(in) :: orb(:)
      type(memo_cache), intent(in) :: cache
      real(dp), intent(in) :: metric(:,:),s(:,:),h(:,:),enuc,points(:,:),weights(:)
      integer, intent(in) :: occ(2)
      integer(c_signed_char), intent(in) :: mask(:,:)
      type(operator) :: dens(2),fock(2)
      type(cumat_r) :: xm,ym
      real(dp), allocatable :: x(:,:),c(:,:),coef(:,:),eig(:),p(:,:,:),total(:,:),j(:,:),vx(:,:,:),f(:,:)
      real(dp), allocatable :: ao(:,:,:),rho(:,:,:),dv(:,:,:)
      real(dp), allocatable :: old_density(:),alpha(:),beta(:),hvec(:)
      logical :: converged,switched,keep_grid,used_pseudo
      real(dp) :: exc,part,ej,energy,previous,gap,next_gap,factor
      integer :: n,i,k,iter,lo,hi,nb,spins,np,first,last,streak(2)
      n=size(s,1)
      spins=merge(2,1,open)
      factor=real(3-spins,dp)
      allocate(old_density(n*(n+1)/2),eig(n),c(n,n),coef(n,n),p(n,n,2),j(n,n),vx(n,n,2),dv(n,n,2))
      x=s
      call diagonalize(x,eig)
      if (minval(eig)<1.d-9) error stop "linearly dependent orbitals"
      do i=1,n
         x(:,i)=x(:,i)/sqrt(eig(i))
      enddo
      call xm%init(n,x)
      call ym%init(n,matmul(s,x))
      ! Core guess. Closed-shell operators hold total density, XC uses spin densities.
      np=size(old_density)
      allocate(alpha(np),beta(np),hvec(np))
      call sprepack("L",n,hvec,h)
      call initial_guess_1e(n,np,occ(1),occ(2),open,hvec,x,old_density,alpha,beta)
      if (open) then
         call spunpack_rho("L",n,alpha,c)
         call dens(1)%Sets_data_AO(c)
         call spunpack_rho("L",n,beta,c)
         call dens(2)%Sets_data_AO(c)
      else
         call spunpack_rho("L",n,old_density,c)
         call dens(1)%Sets_data_AO(c)
      endif
      deallocate(alpha,beta,hvec)
      call converger_init(n,open)
      ! initial_guess_1e returns doubled off-diagonals. Seed convergence
      ! with the raw total density, as in the original spherical driver.
      total=dens(1)%data_AO
      if (open) total=total+dens(2)%data_AO
      call sprepack("L",n,old_density,total)
      streak=0
      previous=1.d20
      gap=10
      nb=min(4096,size(weights))
      ! Reuse small grids. On larger systems keep only one AO tile.
      keep_grid=32_8*n*size(weights)<=256_8*1024**2
      allocate(ao(merge(size(weights),nb,keep_grid),n,0:3),rho(4,nb,2))
      if (keep_grid) call grid_values(orb,points,ao,mask)
      do iter=1,nmax
         p(:,:,1)=dens(1)%data_AO/factor
         if (open) then
            p(:,:,2)=dens(2)%data_AO
         else
            p(:,:,2)=p(:,:,1)
         endif
         total=sum(p,dim=3)
         call packed_j(cache,total,metric,j,ej)
         exc=0
         vx=0
         do lo=1,size(weights),nb
            hi=min(lo+nb-1,size(weights))
            first=merge(lo,1,keep_grid)
            last=first+hi-lo
            if (.not.keep_grid) call grid_values(orb,points(:,lo:hi),ao(:last,:,:),mask(:,lo:hi))
            call xc(ao(first:last,:,:),weights(lo:hi),p,rho(:,:hi-lo+1,:),part,dv)
            exc=exc+part
            vx=vx+dv
         enddo
         energy=enuc+sum(total*h)+ej+exc
         if (.not.ieee_is_finite(energy)) error stop "nonfinite spherical energy"
         do k=1,spins
            f=h+j+vx(:,:,k)
            call fock(k)%Sets_data_AO(f)
         enddo
         if (open) then
            call converger_setup(iter,n,dens(1),fock(1),energy,xm,ym,dens(2),fock(2))
         else
            call converger_setup(iter,n,dens(1),fock(1),energy,xm,ym)
         endif
         next_gap=huge(1._dp)
         do k=1,spins
            call scf_update_spin(iter,k,occ(k),factor,gap,xm,fock(k),dens(k), &
                                 c,coef,eig,full_transform=.true.,allow_pseudo=.false., &
                                 streak=streak(k),used_pseudo=used_pseudo)
            if (occ(k)>0.and.occ(k)<n) next_gap=min(next_gap,eig(occ(k)+1)-eig(occ(k)))
            if (.not.all(ieee_is_finite(dens(k)%data_AO))) error stop "nonfinite density"
         enddo
         total=dens(1)%data_AO
         if (open) total=total+dens(2)%data_AO
         call scf_accept_density(old_density,total,previous,energy,iter,converged,open,switched)
         if (iter>1.and.converged) exit
         previous=energy
         gap=next_gap
      enddo
      call converger_finalise()
      call xm%destroy()
      call ym%destroy()
      if (iter>nmax) error stop "spherical SCF did not converge"
      print '(a,f24.12)',"Spherical PBE energy (Eh) ",energy
   end subroutine
end module

! Small-system validation executable. See README.md for the input contract.
program shell_pbe
   use basis_data, only: rmax,rmaxs
   use basis_subs, only: molecular_shells, inspect_basis
   use shell_model, only: dp, shell, enumerate, integrals, grid_values, shell_bounds, direct_j, factor_metric, &
      build_packed, packed_j, memo_cache, plan_memo
   use omp_lib, only: omp_get_wtime
   use iso_c_binding, only: c_signed_char
   use shell_solver, only: solve
   use ieee_arithmetic, only: ieee_is_finite
   use garcha_mod, only: nr2,rm2,e_,wang,e3,wang3
   use lio_interface, only: gridlio
   implicit none
   interface
      subroutine shell_grid3(n,z,xyz,nr,rm,e50,w50,e194,w194,cap,points,w,count, &
                             ns,atom,ell,bounds,mask) bind(c)
         use iso_c_binding, only: c_int,c_double,c_signed_char
         integer(c_int), value :: n,cap,ns
         integer(c_int), intent(in) :: atom(*),ell(*)
         real(c_double), intent(in) :: bounds(3,*)
         integer(c_signed_char), intent(out) :: mask(*)
         integer(c_int), intent(in) :: z(*),nr(0:*)
         real(c_double), intent(in) :: xyz(3,*),rm(0:*),e50(50,3),w50(50),e194(194,3),w194(194)
         real(c_double), intent(out) :: points(3,*),w(*)
         integer(c_int), intent(out) :: count
      end subroutine
   end interface
   type(molecular_shells) :: model
   type(shell), allocatable :: orb(:),aux(:)
   real(dp), allocatable :: xyz(:,:),points(:,:),weights(:),ao(:,:,:),p(:,:,:),s(:,:),t(:,:),v(:,:),metric(:,:)
   real(dp), allocatable, target :: b(:,:,:)
   real(dp), pointer :: flat(:,:)
   real(dp) :: enuc,distance
   integer, allocatable :: z(:)
   integer :: nat,ng,n,m,occ(2),i,j,stat,file
   character(32) :: mode
   logical :: native,direct,screen,packed,mixed,custom_cut
   type(memo_cache) :: cache
   real(dp) :: start
   integer(8) :: cache_bytes
   integer :: cap,ns,stored
   character(32) :: option
   integer(c_signed_char), allocatable :: mask(:,:)
   real(dp), allocatable :: bounds(:,:)

   call get_command_argument(1,mode)
   if (mode/="fixed" .and. mode/="scf" .and. mode/="fit") error stop "expected fixed, scf or fit"
   ! Input and output are native double-precision streams, not Amber restarts.
   open(newunit=file,file="geometry",status="old",action="read")
   read(file,*) nat,ng,occ
   if (nat<1 .or. ng<0) error stop "empty geometry or grid"
   allocate(z(nat),xyz(3,nat))
   do i=1,nat
      read(file,*) z(i),xyz(:,i)
   enddo
   close(file)
   if (.not.all(ieee_is_finite(xyz))) error stop "bad coordinates"
   native=ng==0
   call inspect_basis("basis","",.false.,z,model,stat)
   if (stat/=0) error stop "invalid basis"
   n=model%orbital%nsph
   m=model%auxiliary%nsph
   call enumerate(model%orbital,z,xyz,orb)
   custom_cut=.false.
   mixed=.false.
   packed=.false.
   direct=.false.
   screen=.false.
   do i=2,command_argument_count()
      call get_command_argument(i,option)
      if (index(option,"rmax=")==1) then
         if (custom_cut) error stop "duplicate rmax"
         custom_cut=.true.
         read(option(6:),*,iostat=stat) rmax
         if (stat/=0) error stop "invalid rmax"
         if (.not.ieee_is_finite(rmax).or.rmax<rmaxs) error stop "invalid MEMO cutoff"
         cycle
      endif
      select case(option)
      case("packed","memo")
         mixed=option=="memo"
         if (packed) error stop "duplicate packed"
         packed=.true.
      case("direct")
         if (direct) error stop "duplicate direct"
         direct=.true.
      case("screen")
         if (screen) error stop "duplicate screen"
         screen=.true.
      case default
         error stop "unknown option"
      end select
   enddo
   if (custom_cut.and..not.mixed) error stop "rmax requires memo"
   if (packed.and.direct) error stop "choose packed or direct"
   cache_bytes=0
   if (packed) then
      if (n>46340) error stop "packed index overflow"
      call plan_memo(orb,m,mixed,cache,cache_bytes)
      if (cache_bytes>4_8*1024**3) error stop "packed B exceeds 4 GiB"
   endif
   if (mode=="fit") then
      if (ng/=0 .or. screen) error stop "fit expects no grid or screening"
      if (8.d0*(real(m,dp)*m+real(m,dp)*size(orb)+4.d0*n*n)>1024.d0**3) error stop "fit exceeds 1 GiB"
      call enumerate(model%auxiliary,z,xyz,aux)
      allocate(p(n,n,2),metric(m,m),s(n,n),t(n,n))
      open(newunit=file,file="input.bin",access="stream",form="unformatted",status="old")
      read(file) p
      close(file)
      if (.not.all(ieee_is_finite(p)) .or. any(occ<0) .or. any(occ>n)) error stop "invalid fit input"
      s=sum(p,dim=3)
      if (maxval(abs(s-transpose(s)))>1.d-10) error stop "asymmetric density"
      print *, "Orbitals and auxiliaries",n,m
      start=omp_get_wtime()
      call factor_metric(aux,metric)
      print *, "Metric seconds",omp_get_wtime()-start
      if (packed) then
         print *, "Stored three-center bytes",cache_bytes
         start=omp_get_wtime()
         call build_packed(orb,aux,cache)
         print *, "Packed build seconds",omp_get_wtime()-start
         do i=1,5
            start=omp_get_wtime()
            call packed_j(cache,s,metric,t)
            print *, "Packed J seconds",omp_get_wtime()-start
         enddo
      else
         start=omp_get_wtime()
         call direct_j(orb,aux,s,metric,t)
         print *, "Direct J seconds",omp_get_wtime()-start
      endif
      if (.not.all(ieee_is_finite(t))) error stop "invalid J"
      open(newunit=file,file="result.bin",access="stream",form="unformatted",status="replace")
      write(file) 0.5_dp*sum(s*t),t
      close(file)
      stop
   endif
   ns=0
   if (screen) then
      if (.not.native) error stop "screen requires native grid"
      ns=size(orb)
   endif
   allocate(bounds(3,size(orb)))
   bounds=0
   if (ns>0) call shell_bounds(orb,bounds)
   allocate(mask(0,0))
   if (native) then
      if (any(z<1) .or. any(z>ubound(nr2,1))) error stop "unsupported grid element"
      call gridlio()
      cap=sum(2*nr2(z)*merge(590,194,z==26))
      if (cap<=0 .or. cap>10000000) error stop "invalid grid capacity"
      if (real(ns,dp)*cap>1024.d0**3) error stop "screening mask too large"
      deallocate(mask)
      allocate(points(3,cap),weights(cap),mask(ns,cap))
      call shell_grid3(nat,z,xyz,nr2,rm2,e_,wang,e3,wang3,cap,points,weights,ng, &
                       ns,orb%atom,orb%basis%l,bounds,mask)
      if (ng<=0) error stop "grid generation failed"
      print *, "LIO level 3 points",ng
   endif
   stored=merge(0,m,direct.or.packed)
   print *, "Stored three-center bytes",8_8*n*n*stored+cache_bytes
   if (cache_bytes+real(size(mask),dp)+8.d0*(real(n,dp)*n*stored+4.d0*ng*n+real(m,dp)*m)>1024.d0**3) &
      error stop "B, metric and grid exceed 1 GiB"
   if (.not.native) allocate(points(3,ng),weights(ng))
   call enumerate(model%auxiliary,z,xyz,aux)
   allocate(ao(ng,n,0:3),p(n,n,2),s(n,n),t(n,n),v(n,n),b(n,n,stored),metric(m,m))
   open(newunit=file,file="input.bin",status="old",access="stream",form="unformatted",action="read")
   if (.not.native) read(file) points,weights
   read(file) p
   close(file)
   if (.not.all(ieee_is_finite(points(:,:ng))) .or. .not.all(ieee_is_finite(weights(:ng)))) error stop "bad grid"
   if (native .and. mode=="fixed") then
      open(newunit=file,file="grid.bin",access="stream",form="unformatted",status="replace")
      write(file) points(:,:ng),weights(:ng)
      close(file)
      if (ns>0) then
         open(newunit=file,file="mask.bin",access="stream",form="unformatted",status="replace")
         write(file) mask(:,:ng)
         close(file)
      endif
   endif
   enuc=0
   do i=1,nat
      do j=1,i-1
         distance=norm2(xyz(:,i)-xyz(:,j))
         if (distance<1.d-10) error stop "coincident nuclei"
         enuc=enuc+z(i)*z(j)/distance
      enddo
   enddo
   if (.not.all(ieee_is_finite(p)) .or. maxval(abs(p(:,:,1)-transpose(p(:,:,1))))>1.d-10 .or. &
       maxval(abs(p(:,:,2)-transpose(p(:,:,2))))>1.d-10) error stop "invalid initial spin density"
   call integrals(orb,aux,xyz,z,s,t,v,b,metric)
   call grid_values(orb,points(:,:ng),ao,mask)
   flat(1:n*n,1:stored)=>b
   if (packed) call build_packed(orb,aux,cache)
   call solve(s,t,v,flat,metric,ao,weights(:ng),occ,enuc,p,mode=="fixed",orb,aux,cache)
end program

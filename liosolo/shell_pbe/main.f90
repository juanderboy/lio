! Small-system validation executable. See README.md for the input contract.
program shell_pbe
   use basis_subs, only: molecular_shells, inspect_basis
   use shell_model, only: dp, shell, enumerate, integrals, grid_values
   use shell_solver, only: solve
   use ieee_arithmetic, only: ieee_is_finite
   use garcha_mod, only: nr2,rm2,e_,wang,e3,wang3
   use lio_interface, only: gridlio
   implicit none
   interface
      subroutine shell_grid3(n,z,xyz,nr,rm,e50,w50,e194,w194,cap,points,w,count) bind(c)
         use iso_c_binding, only: c_int,c_double
         integer(c_int), value :: n,cap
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
   logical :: native
   integer :: cap

   call get_command_argument(1,mode)
   if (mode/="fixed" .and. mode/="scf") error stop "expected fixed or scf"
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
   if (native) then
      if (any(z<1) .or. any(z>ubound(nr2,1))) error stop "unsupported grid element"
      call gridlio()
      cap=sum(2*nr2(z)*merge(590,194,z==26))
      if (cap<=0 .or. cap>10000000) error stop "invalid grid capacity"
      allocate(points(3,cap),weights(cap))
      call shell_grid3(nat,z,xyz,nr2,rm2,e_,wang,e3,wang3,cap,points,weights,ng)
      if (ng<=0) error stop "grid generation failed"
      print *, "LIO level 3 points",ng
   endif
   call inspect_basis("basis","",.false.,z,model,stat)
   if (stat/=0) error stop "invalid basis"
   n=model%orbital%nsph
   m=model%auxiliary%nsph
   if (8.d0*(real(n,dp)*n*m+4.d0*ng*n+real(m,dp)*m)>1024.d0**3) &
      error stop "B, metric and grid exceed 1 GiB"
   if (.not.native) allocate(points(3,ng),weights(ng))
   call enumerate(model%orbital,z,xyz,orb)
   call enumerate(model%auxiliary,z,xyz,aux)
   allocate(ao(ng,n,0:3),p(n,n,2),s(n,n),t(n,n),v(n,n),b(n,n,m),metric(m,m))
   open(newunit=file,file="input.bin",status="old",access="stream",form="unformatted",action="read")
   if (.not.native) read(file) points,weights
   read(file) p
   close(file)
   if (.not.all(ieee_is_finite(points(:,:ng))) .or. .not.all(ieee_is_finite(weights(:ng)))) error stop "bad grid"
   if (native .and. mode=="fixed") then
      open(newunit=file,file="grid.bin",access="stream",form="unformatted",status="replace")
      write(file) points(:,:ng),weights(:ng)
      close(file)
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
   call grid_values(orb,points(:,:ng),ao)
   flat(1:n*n,1:m)=>b
   call solve(s,t,v,flat,metric,ao,weights(:ng),occ,enuc,p,mode=="fixed")
end program

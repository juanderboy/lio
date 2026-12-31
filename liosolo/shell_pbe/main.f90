! Small-system validation executable. See README.md for the input contract.
program shell_pbe
   use basis_subs, only: molecular_shells, inspect_basis
   use shell_model, only: dp, shell, enumerate, integrals, grid_values
   use shell_solver, only: solve
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   type(molecular_shells) :: model
   type(shell), allocatable :: orb(:),aux(:)
   real(dp), allocatable :: xyz(:,:),points(:,:),weights(:),ao(:,:,:),p(:,:,:),s(:,:),t(:,:),v(:,:),metric(:,:)
   real(dp), allocatable, target :: b(:,:,:)
   real(dp), pointer :: flat(:,:)
   real(dp) :: enuc,distance
   integer, allocatable :: z(:)
   integer :: nat,ng,n,m,occ(2),i,j,stat,file
   character(32) :: mode

   call get_command_argument(1,mode)
   if (mode/="fixed" .and. mode/="scf") error stop "expected fixed or scf"
   ! Input and output are native double-precision streams, not Amber restarts.
   open(newunit=file,file="geometry",status="old",action="read")
   read(file,*) nat,ng,occ
   if (nat<1 .or. ng<1) error stop "empty geometry or grid"
   allocate(z(nat),xyz(3,nat))
   do i=1,nat
      read(file,*) z(i),xyz(:,i)
   enddo
   close(file)
   if (.not.all(ieee_is_finite(xyz))) error stop "bad coordinates"
   call inspect_basis("basis","",.false.,z,model,stat)
   if (stat/=0) error stop "invalid basis"
   n=model%orbital%nsph
   m=model%auxiliary%nsph
   if (8.d0*(real(n,dp)*n*m+4.d0*ng*n+real(m,dp)*m)>1024.d0**3) &
      error stop "B, metric and grid exceed 1 GiB"
   call enumerate(model%orbital,z,xyz,orb)
   call enumerate(model%auxiliary,z,xyz,aux)
   allocate(points(3,ng),weights(ng),ao(ng,n,0:3),p(n,n,2),s(n,n),t(n,n),v(n,n),b(n,n,m),metric(m,m))
   open(newunit=file,file="input.bin",status="old",access="stream",form="unformatted",action="read")
   read(file) points,weights,p
   close(file)
   if (.not.all(ieee_is_finite(points)) .or. .not.all(ieee_is_finite(weights))) error stop "bad grid"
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
   call grid_values(orb,points,ao)
   flat(1:n*n,1:m)=>b
   call solve(s,t,v,flat,metric,ao,weights,occ,enuc,p,mode=="fixed")
end program

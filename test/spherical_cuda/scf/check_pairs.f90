! Fixed density and fit coefficients, no SCF. The test build returns before
! the separate metric and XC terms in both copies of spherical_gradient.
program check_pairs
   use shell_model, only: dp, shell, enumerate, xc_tile
   use shell_gradient, only: spherical_gradient
   use basis_subs, only: molecular_shells, inspect_basis
   implicit none
   integer, parameter :: nq=3, ns=260, cases(5)=[0,1,125,126,257]
   integer :: z(nq),i,j,k,n,m,stat,last,owner(0)
   real(dp) :: xyz(3,ns),q(ns),g(3,ns),empty(0),pts(3,0)
   real(dp), allocatable :: p(:,:,:),h(:,:),vx(:,:,:),fit(:)
   type(molecular_shells) :: model
   type(shell), allocatable :: orb(:),aux(:)
   type(xc_tile), allocatable :: tiles(:)
   z=[8,1,1]
   xyz(:,1)=0
   xyz(:,2)=[0._dp,1.4_dp,1.1_dp]
   xyz(:,3)=[0._dp,-1.4_dp,1.1_dp]
   q(:nq)=real(z,dp)
   do i=nq+1,ns
      xyz(:,i)=[sin(real(i,dp)),cos(real(i,dp)),2._dp+0.04_dp*(i-nq)]
      q(i)=merge(0._dp,(-1._dp)**i*0.125_dp,mod(i,7)==0)
   enddo
   call inspect_basis("basis","",.false.,z,model,stat)
   if (stat/=0) error stop "Cannot load def2-TZVP"
   call enumerate(model%orbital,z,xyz,orb)
   call enumerate(model%auxiliary,z,xyz,aux)
   if (maxval(orb%basis%l)/=3) error stop "Missing f shell"
   n=model%orbital%nsph
   m=model%auxiliary%nsph
   allocate(p(n,n,2),h(n,n),vx(n,n,2),fit(m))
   do j=1,n
      do i=1,n
         p(i,j,1)=sin(real(i+j,dp))/n
         p(i,j,2)=cos(real(i-j,dp))/n
         h(i,j)=cos(real(i+j,dp))/n
      enddo
   enddo
   vx=0
   fit=[(sin(real(i,dp))/m,i=1,m)]
   open(20,file="pairs.bin",form="unformatted",access="stream",status="replace")
   do k=1,size(cases)
      last=nq+cases(k)
      call spherical_gradient(orb,aux,tiles,xyz(:,:last),z,q(:last),p,h,h,vx,fit,16._dp, &
                              pts,empty,owner,empty,g(:,:last))
      if (maxval(abs(sum(g(:,:last),dim=2)))>1.e-9_dp) error stop "Translation residual"
      write(20) g(:,:last)
   enddo
   close(20)
end program

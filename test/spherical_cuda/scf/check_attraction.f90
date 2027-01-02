! Compare the assembled operator to independent, unbatched shell calls.
! No SCF or density fitting is required for this matrix check.
program check_attraction
   use shell_model, only: dp, shell, enumerate, integrals
   use basis_subs, only: molecular_shells, inspect_basis
   use one_electron, only: one_electron_block
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: nq=3, ns=nq+129
   integer, parameter :: cases(4)=[0,1,128,129]
   integer :: z(nq),i,j,k,n,m,stat,last
   real(dp) :: xyz(3,ns),q(ns),err(3),empty(0,0,0)
   real(dp), allocatable :: s(:,:),t(:,:),v(:,:),metric(:,:),pair(:,:,:)
   type(molecular_shells) :: model
   type(shell), allocatable :: orb(:),aux(:)
   z=[8,1,1]
   xyz(:,1)=0
   xyz(:,2)=[0._dp,1.4_dp,1.1_dp]
   xyz(:,3)=[0._dp,-1.4_dp,1.1_dp]
   q(:nq)=real(z,dp)
   do i=nq+1,ns
      xyz(:,i)=[sin(real(i,dp)),cos(real(i,dp)),0.07_dp*(i-nq)]
      q(i)=(-1._dp)**i*0.125_dp
   enddo
   call inspect_basis("basis","",.false.,z,model,stat)
   if (stat/=0) error stop "Cannot load def2-TZVP"
   call enumerate(model%orbital,z,xyz,orb)
   call enumerate(model%auxiliary,z,xyz,aux)
   if (maxval(orb%basis%l)/=3) error stop "Missing f shell"
   n=model%orbital%nsph
   m=model%auxiliary%nsph
   allocate(s(n,n),t(n,n),v(n,n),metric(m,m))
   do k=1,4
      ! No MM, partial tile, exactly one tile, then a partial second tile.
      last=nq+cases(k)
      call integrals(orb,aux,xyz(:,:last),z,s,t,v,empty,metric,q(:last))
      err=0
      do i=1,size(orb)
         do j=1,i
            associate(a=>orb(i),b=>orb(j))
               call one_electron_block(a%basis,b%basis,a%center,b%center,xyz(:,:last),q(:last),nq,.true.,pair,stat)
               if (stat/=0.or..not.all(ieee_is_finite(pair))) error stop "Invalid reference"
               associate(l=>a%first,h=>a%last,u=>b%first,w=>b%last)
                  err(1)=max(err(1),maxval(abs(s(l:h,u:w)-pair(:,:,1))))
                  err(2)=max(err(2),maxval(abs(t(l:h,u:w)-pair(:,:,2))))
                  err(3)=max(err(3),maxval(abs(v(l:h,u:w)-pair(:,:,3)-pair(:,:,4))))
               end associate
            end associate
         enddo
      enddo
      print *, "MM sites, max errors in S, T and V",last-nq,err
      if (.not.all(ieee_is_finite(s)).or..not.all(ieee_is_finite(t)).or. &
          .not.all(ieee_is_finite(v)).or.maxval(err)>1.d-10) error stop "Operator mismatch"
   enddo
end program

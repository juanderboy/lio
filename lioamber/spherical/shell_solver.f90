module shell_solver
   use shell_model, only: dp, diagonalize, shell, direct_j, packed_j, memo_cache
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: solve, xc
   integer, parameter :: history=8
   interface
      subroutine shell_pbe_points(n,rho,weights,deriv,energy,local) bind(c)
         use iso_c_binding, only: c_int,c_double
         integer(c_int), value :: n
         real(c_double), intent(in) :: rho(4,n,2),weights(n)
         real(c_double), optional, intent(out) :: local(n)
         real(c_double), intent(out) :: deriv(4,n,2),energy
      end subroutine
      subroutine dgesv(n,nrhs,a,lda,ipiv,b,ldb,info)
         integer :: n,nrhs,lda,ldb,ipiv(*),info
         double precision :: a(lda,*),b(ldb,*)
      end subroutine
   end interface
contains
   subroutine xc(ao,weights,p,rho,exc,vxc,partials,local,projected,timing)
      use omp_lib, only: omp_get_wtime
      real(dp), optional, intent(inout) :: timing(3)
      real(dp) :: tick,stamp
      real(dp), optional, intent(out) :: partials(:,:,:),local(:)
      real(dp), intent(in) :: ao(:,:,0:),weights(:),p(:,:,:)
      real(dp), intent(out) :: rho(:,:,:),exc
      real(dp), optional, intent(out) :: vxc(:,:,:),projected(:,:,:)
      real(dp), allocatable :: work(:,:),deriv(:,:,:)
      integer :: n,s,d,i,k,channels
      n=size(weights)
      if (present(timing)) tick=omp_get_wtime()
      allocate(work(n,size(p,1)),deriv(4,n,2))
      ! Closed shells supply identical spin matrices. Reuse only exact
      ! matches, including when optional projections are requested.
      channels=2
      if (all(p(:,:,1)==p(:,:,2))) channels=1
      do s=1,channels
         work=matmul(ao(:,:,0),p(:,:,s))
         if (present(projected)) projected(:,:,s)=2*work
         ! Traverse consecutive points, preserving the orbital summation order.
         rho(:,:,s)=0._dp
         do i=1,size(work,2)
            do k=1,n
               rho(:,k,s)=rho(:,k,s)+work(k,i)*ao(k,i,0:3)
            enddo
         enddo
         rho(2:4,:,s)=2*rho(2:4,:,s)
      enddo
      if (channels==1) then
         rho(:,:,2)=rho(:,:,1)
         if (present(projected)) projected(:,:,2)=projected(:,:,1)
      endif
      if (.not.all(ieee_is_finite(rho))) error stop "non-finite density"
      if (present(timing)) then
         stamp=omp_get_wtime()
         timing(1)=timing(1)+(stamp-tick)
         tick=stamp
      endif
      call shell_pbe_points(n,rho,weights,deriv,exc,local)
      if (present(timing)) then
         stamp=omp_get_wtime()
         timing(2)=timing(2)+(stamp-tick)
         tick=stamp
      endif
      if (present(partials)) partials=deriv
      if (.not.present(vxc)) return
      if (channels==1) then
         if (any(deriv(:,:,1)/=deriv(:,:,2))) channels=2
      endif
      do s=1,channels
         do i=1,size(work,2)
            work(:,i)=0.5_dp*deriv(1,:,s)*ao(:,i,0)
            do d=1,3
               work(:,i)=work(:,i)+deriv(d+1,:,s)*ao(:,i,d)
            enddo
         enddo
         vxc(:,:,s)=matmul(transpose(ao(:,:,0)),work)
         vxc(:,:,s)=vxc(:,:,s)+transpose(vxc(:,:,s))
      enddo
      if (channels==1) vxc(:,:,2)=vxc(:,:,1)
      if (present(timing)) then
         stamp=omp_get_wtime()
         timing(3)=timing(3)+(stamp-tick)
         tick=stamp
      endif
   end subroutine

   subroutine extrapolate(f,residual,fh,eh,iter)
      real(dp), intent(inout) :: f(:,:,:),fh(:,:,:,:),eh(:,:,:,:)
      real(dp), intent(in) :: residual(:,:,:)
      integer, intent(in) :: iter
      integer :: n,i,j,slot,ipiv(history+1),info
      real(dp) :: gram(history+1,history+1),rhs(history+1)
      slot=mod(iter-1,history)+1
      fh(:,:,:,slot)=f
      eh(:,:,:,slot)=residual
      n=min(iter,history)
      if (n<2) return
      gram=0
      do j=1,n
         do i=1,n
            gram(i,j)=sum(eh(:,:,:,i)*eh(:,:,:,j))
         enddo
      enddo
      gram=gram/max(maxval(gram),tiny(1.d0))
      gram(:n,n+1)=1
      gram(n+1,:n)=1
      rhs=0
      rhs(n+1)=1
      call dgesv(n+1,1,gram,history+1,ipiv,rhs,history+1,info)
      if (info/=0 .or. maxval(abs(rhs))>1.d5) return
      f=0
      do i=1,n
         f=f+rhs(i)*fh(:,:,:,i)
      enddo
   end subroutine

   ! Two spin densities, including for a singlet. Use a common orthonormal
   ! basis for the two DIIS commutators. Never use an extrapolated energy.
   subroutine solve(s,t,v,b,metric,ao,weights,occ,enuc,p,fixed,orb,aux,cache)
      type(memo_cache), intent(in) :: cache
      type(shell), intent(in) :: orb(:),aux(:)
      real(dp), intent(in) :: s(:,:),t(:,:),v(:,:),b(:,:),metric(:,:),ao(:,:,0:),weights(:),enuc
      integer, intent(in) :: occ(2)
      logical, intent(in) :: fixed
      real(dp), intent(inout) :: p(:,:,:)
      real(dp), allocatable :: x(:,:),eig(:),f(:,:,:),res(:,:,:),j(:,:),total(:,:),rhs(:),rho(:,:,:)
      real(dp), allocatable :: vx(:,:,:),fh(:,:,:,:),eh(:,:,:,:),c(:,:),trial(:,:,:)
      real(dp) :: exc,energy,previous,err,change,et,ev,ej,spin
      integer :: n,i,k,iter,file
      n=size(s,1)
      if (any(occ<0) .or. any(occ>n) .or. occ(1)<occ(2)) error stop "invalid occupations"
      allocate(eig(n),f(n,n,2),res(n,n,2),vx(n,n,2),rho(4,size(weights),2),trial(n,n,2))
      allocate(fh(n,n,2,history),eh(n,n,2,history))
      x=s
      call diagonalize(x,eig)
      if (minval(eig)<1.d-9) error stop "linearly dependent orbitals"
      do i=1,n
         x(:,i)=x(:,i)/sqrt(eig(i))
      enddo
      allocate(j(n,n))
      previous=huge(1.d0)
      change=huge(1.d0)
      do iter=1,100
         total=sum(p,dim=3)
         if (allocated(cache%cool)) then
            call packed_j(cache,total,metric,j)
         else if (size(b)==0) then
            call direct_j(orb,aux,total,metric,j)
         else
            rhs=matmul(transpose(b),reshape(total,[n*n]))
            rhs=matmul(metric,matmul(transpose(metric),rhs))
            j=reshape(matmul(b,rhs),[n,n])
         endif
         call xc(ao,weights,p,rho,exc,vx)
         et=sum(t*total)
         ev=sum(v*total)
         ej=0.5_dp*sum(j*total)
         energy=enuc+et+ev+ej+exc
         do k=1,2
            f(:,:,k)=t+v+j+vx(:,:,k)
            res(:,:,k)=matmul(f(:,:,k),matmul(p(:,:,k),s))
            res(:,:,k)=matmul(transpose(x),matmul(res(:,:,k)-transpose(res(:,:,k)),x))
         enddo
         err=maxval(abs(res))
         if (.not.ieee_is_finite(energy) .or. .not.all(ieee_is_finite(res))) error stop "invalid SCF"
         print '(i4,1x,f22.12,1x,es12.4)',iter,energy,err
         if (fixed .or. (abs(energy-previous)<1.d-10 .and. err<1.d-7 .and. change<1.d-7)) then
            spin=0.5_dp*(occ(1)-occ(2))
            spin=spin*(spin+1)+occ(2)-sum(matmul(s,matmul(p(:,:,1),s))*p(:,:,2))
            open(newunit=file,file="result.bin",access="stream",form="unformatted",status="replace")
            write(file) energy,et,ev,ej,exc,enuc,spin,p,j,vx
            if (fixed) write(file) rho,ao
            close(file)
            return
         endif
         previous=energy
         call extrapolate(f,res,fh,eh,iter)
         do k=1,2
            c=matmul(transpose(x),matmul(f(:,:,k),x))
            call diagonalize(c,eig)
            c=matmul(x,c(:,:occ(k)))
            trial(:,:,k)=matmul(c,transpose(c))
         enddo
         change=maxval(abs(trial-p))
         p=trial
      enddo
      error stop "SCF did not converge"
   end subroutine
end module

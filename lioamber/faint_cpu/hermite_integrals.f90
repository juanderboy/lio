module hermite_integrals
   use iso_fortran_env, only: dp => real64
   implicit none
   private
   public :: hermite, coulomb_derivatives, coulomb_batch
   real(dp), parameter :: pi = acos(-1.0_dp)
contains

! Hermite expansion along one axis. The Gaussian product prefactor is
! applied once in three dimensions by the caller.
pure subroutine hermite(la, lb, pa, pb, p, e)
   integer, intent(in) :: la, lb
   real(dp), intent(in) :: pa, pb, p
   real(dp), intent(out) :: e(-1:,0:,0:)
   integer :: i,j,t,u,v
   real(dp) :: shift

   e = 0
   e(0,0,0) = 1
   do j = 0, lb
      do i = 0, la
         if (i+j == 0) cycle
         u = i
         v = j
         if (i > 0) then
            u = i-1
            shift = pa
         else
            v = j-1
            shift = pb
         endif
         do t = 0, i+j
            e(t,i,j) = e(t-1,u,v)/(2*p) + shift*e(t,u,v) + (t+1)*e(t+1,u,v)
         enddo
      enddo
   enddo
end subroutine

! F_m(x) = integral from 0 to 1 of t^(2m) exp(-x*t*t) dt.
! Use the positive series at the highest order and recurse down for
! small arguments. Above the crossover upward recursion is well conditioned.
pure subroutine boys(x,f)
   real(dp), intent(in) :: x
   real(dp), intent(out) :: f(0:)
   real(dp) :: term, ex
   integer :: m,k,n

   n = ubound(f,1)
   ex = exp(-x)
   if (x > n+1) then
      f(0) = 0.5_dp*sqrt(pi/x)*erf(sqrt(x))
      do m = 1,n
         f(m) = ((2*m-1)*f(m-1)-ex)/(2*x)
      enddo
   else
      term = ex/(2*n+1)
      f(n) = term
      k = 0
      do while (k < 256)
         k = k+1
         term = term*x/(n+k+0.5_dp)
         f(n) = f(n)+term
         if (term <= epsilon(term)*f(n)) exit
      enddo
      do m = n,1,-1
         f(m-1) = (2*x*f(m)+ex)/(2*m-1)
      enddo
   endif
end subroutine

! R(t,u,v) at order zero. A descending total degree preserves the lower
! derivatives needed from the previous Boys order. Only t+u+v <= n is used.
pure subroutine coulomb_derivatives(p,pc,work)
   real(dp), intent(in) :: p,pc(3)
   real(dp), intent(out) :: work(0:,0:,0:)
   real(dp) :: f(0:ubound(work,1)),value
   integer :: n,m,d,i,j,k,axis,idx(3)

   n = ubound(work,1)
   call boys(p*dot_product(pc,pc),f)
   work = 0
   do m = n,0,-1
      do d = n-m,1,-1
         do k = 0,d
            do j = 0,d-k
               i = d-j-k
               idx = [i,j,k]
               axis = maxloc(idx,dim=1)
               idx(axis) = idx(axis)-1
               value = pc(axis)*work(idx(1),idx(2),idx(3))
               if (idx(axis) > 0) then
                  idx(axis) = idx(axis)-1
                  value = value + (idx(axis)+1)*work(idx(1),idx(2),idx(3))
               endif
               work(i,j,k) = value
            enddo
         enddo
      enddo
      work(0,0,0) = (-2*p)**m*f(m)
   enddo
end subroutine

! Same descending Hermite recurrence and axis choice as coulomb_derivatives.
! The first index spans independent sites so each recurrence vectorizes.
pure subroutine coulomb_batch(p,pc,work)
   real(dp), intent(in) :: p,pc(:,:)
   real(dp), intent(out) :: work(:,0:,0:,0:)
   real(dp) :: f(0:ubound(work,2),size(pc,1)),power
   integer :: n,m,d,i,j,k,axis,idx(3),a,b,c,l

   n=ubound(work,2)
   do l=1,size(pc,1)
      call boys(p*dot_product(pc(l,:),pc(l,:)),f(:,l))
   enddo
   do m=n,0,-1
      do d=n-m,1,-1
         do k=0,d
            do j=0,d-k
               i=d-j-k
               idx=[i,j,k]
               axis=maxloc(idx,dim=1)
               idx(axis)=idx(axis)-1
               a=idx(1)
               b=idx(2)
               c=idx(3)
               if (idx(axis)>0) then
                  idx(axis)=idx(axis)-1
                  work(:,i,j,k)=pc(:,axis)*work(:,a,b,c)+(idx(axis)+1)*work(:,idx(1),idx(2),idx(3))
               else
                  work(:,i,j,k)=pc(:,axis)*work(:,a,b,c)
               endif
            enddo
         enddo
      enddo
      power=(-2*p)**m
      work(:,0,0,0)=power*f(m,:)
   enddo
end subroutine
end module hermite_integrals

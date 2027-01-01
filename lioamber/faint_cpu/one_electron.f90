! Double-precision shell-pair reference. Independent of global SCF state.
module one_electron
   use iso_fortran_env, only: dp => real64
   use ieee_arithmetic, only: ieee_is_finite
   use hermite_integrals, only: hermite, coulomb_derivatives
   use basis_subs, only: contracted_shell, normalized_contractions, cartesian_powers, cartesian_to_spherical
   implicit none
   private
   integer, parameter, public :: overlap_op=1, kinetic_op=2, nuclear_op=3, external_op=4
   public :: one_electron_block
   real(dp), parameter :: pi = acos(-1.0_dp)
contains

! Hermite Coulomb derivatives, summed separately for nuclei and MM sites.
pure subroutine attraction(p, center, sites, charges, nnuc, r)
   real(dp), intent(in) :: p, center(3), sites(:,:), charges(:)
   integer, intent(in) :: nnuc
   real(dp), intent(out) :: r(0:,0:,0:,:)
   real(dp) :: pc(3)
   real(dp) :: work(0:ubound(r,1),0:ubound(r,1),0:ubound(r,1))
   integer :: s,kind

   r = 0
   do s = 1,size(charges)
      kind = merge(1,2,s <= nnuc)
      pc = center-sites(:,s)
      call coulomb_derivatives(p,pc,work)
      r(:,:,:,kind) = r(:,:,:,kind) - charges(s)*work
   enddo
   r = (2*pi/p)*r
end subroutine

pure subroutine primitive_pair(a,b,alpha,beta,pa,pb,sites,charges,nnuc,block)
   real(dp), intent(in) :: a(3),b(3),alpha,beta,sites(:,:),charges(:)
   integer, intent(in) :: pa(:,:),pb(:,:),nnuc
   real(dp), intent(out) :: block(:,:,:)
   real(dp), allocatable :: e(:,:,:,:),r(:,:,:,:)
   real(dp) :: p,center(3),prefactor,volume,s(3),t(3),w
   integer :: la,lb,n,i,j,k,u,v,x,y,z,limit(3)

   la = maxval(sum(pa,dim=1))
   lb = sum(pb(:,1))
   n = la+lb
   p = alpha+beta
   center = a + (beta/p)*(b-a)
   prefactor = exp(-(alpha/p)*beta*sum((a-b)**2))
   block = 0
   if (prefactor <= 0) return
   volume = (pi/p)**1.5_dp
   allocate(e(-1:n+3,0:la,0:lb+2,3),r(0:n,0:n,0:n,2))
   do k = 1,3
      call hermite(la,lb+2,center(k)-a(k),center(k)-b(k),p,e(:,:,:,k))
   enddo
   call attraction(p,center,sites,charges,nnuc,r)
   do j = 1,size(pb,2)
      do i = 1,size(pa,2)
         do k = 1,3
            u = pa(k,i)
            v = pb(k,j)
            s(k) = e(0,u,v,k)
            t(k) = beta*(2*v+1)*s(k) - 2*beta**2*e(0,u,v+2,k)
            if (v >= 2) t(k) = t(k) - 0.5_dp*v*(v-1)*e(0,u,v-2,k)
         enddo
         block(i,j,overlap_op) = volume*product(s)
         block(i,j,kinetic_op) = volume*(t(1)*s(2)*s(3)+s(1)*t(2)*s(3)+s(1)*s(2)*t(3))
         limit = pa(:,i)+pb(:,j)
         do z = 0,limit(3)
            do y = 0,limit(2)
               do x = 0,limit(1)
                  w = e(x,pa(1,i),pb(1,j),1)*e(y,pa(2,i),pb(2,j),2)*e(z,pa(3,i),pb(3,j),3)
                  block(i,j,nuclear_op:external_op) = block(i,j,nuclear_op:external_op) + w*r(x,y,z,:)
               enddo
            enddo
         enddo
      enddo
   enddo
   block = prefactor*block
end subroutine

! Coordinates in bohr, charges in units of e. Sites are (3,n), nuclei
! first, followed by external point charges. Both potentials include the
! electron sign. No nuclear repulsion, ECP or charge-charge energy is added.
! Each contraction occupies consecutive components in F1.3a order.
pure subroutine one_electron_block(left,right,a,b,sites,charges,nnuc,spherical,block,status,axis)
   integer, optional, intent(in) :: axis
   type(contracted_shell), intent(in) :: left,right
   real(dp), intent(in) :: a(3),b(3),sites(:,:),charges(:)
   integer, intent(in) :: nnuc
   logical, intent(in) :: spherical
   real(dp), allocatable, intent(out) :: block(:,:,:)
   integer, intent(out) :: status
   integer, allocatable :: pa(:,:),pb(:,:)
   real(dp), allocatable :: ca(:,:),cb(:,:),ta(:,:),tb(:,:),pair(:,:,:),cart(:,:,:)
   integer, allocatable :: raised(:,:),lowered(:,:)
   real(dp), allocatable :: low(:,:,:)
   integer :: k,i,j,u,v,nl,nr,lo,ro,op

   status = 1
   if (size(sites,1) /= 3 .or. size(sites,2) /= size(charges)) return
   if (nnuc < 0 .or. nnuc > size(charges)) return
   if (.not. all(ieee_is_finite(sites)) .or. .not. all(ieee_is_finite(charges))) return
   if (.not. all(ieee_is_finite(a)) .or. .not. all(ieee_is_finite(b))) return
   call normalized_contractions(left,ca,status)
   if (status /= 0) return
   call normalized_contractions(right,cb,status)
   if (status /= 0) return
   pa = cartesian_powers(left%l)
   pb = cartesian_powers(right%l)
   nl = size(pa,2)
   nr = size(pb,2)
   allocate(pair(nl,nr,4),cart(nl*size(ca,2),nr*size(cb,2),4))
   if (present(axis)) then
      if (axis<1.or.axis>3) then
         status=1
         return
      endif
      raised=pa
      lowered=pa
      raised(axis,:)=pa(axis,:)+1
      lowered(axis,:)=max(0,pa(axis,:)-1)
      allocate(low(nl,nr,4))
   endif
   cart = 0
   do j = 1,size(cb,1)
      do i = 1,size(ca,1)
         if (present(axis)) then
            ! Differentiate the primitive before contraction. Retain the
            ! original normalization and harmonic transform for both terms.
            call primitive_pair(a,b,left%exponents(i),right%exponents(j),raised,pb,sites,charges,nnuc,pair)
            call primitive_pair(a,b,left%exponents(i),right%exponents(j),lowered,pb,sites,charges,nnuc,low)
            do k=1,nl
               pair(k,:,:)=2*left%exponents(i)*pair(k,:,:)-pa(axis,k)*low(k,:,:)
            enddo
         else
            call primitive_pair(a,b,left%exponents(i),right%exponents(j),pa,pb,sites,charges,nnuc,pair)
         endif
         do v = 1,size(cb,2)
            ro = (v-1)*nr
            do u = 1,size(ca,2)
               lo = (u-1)*nl
               cart(lo+1:lo+nl,ro+1:ro+nr,:) = cart(lo+1:lo+nl,ro+1:ro+nr,:) + ca(i,u)*cb(j,v)*pair
            enddo
         enddo
      enddo
   enddo
   if (.not. all(ieee_is_finite(cart))) then
      status = 1
      return
   endif
   if (.not. spherical) then
      call move_alloc(cart,block)
      return
   endif
   ta = cartesian_to_spherical(left%l)
   tb = cartesian_to_spherical(right%l)
   allocate(block(size(ta,2)*size(ca,2),size(tb,2)*size(cb,2),4))
   do op = 1,4
      do v = 1,size(cb,2)
         ro = (v-1)*nr
         do u = 1,size(ca,2)
            lo = (u-1)*nl
            block((u-1)*size(ta,2)+1:u*size(ta,2),(v-1)*size(tb,2)+1:v*size(tb,2),op) = &
               matmul(transpose(ta),matmul(cart(lo+1:lo+nl,ro+1:ro+nr,op),tb))
         enddo
      enddo
   enddo
end subroutine
end module one_electron

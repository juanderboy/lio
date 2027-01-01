! Shell blocks for density fitting in the Coulomb metric, atomic units.
! No inverse, rank cutoff or electrostatic sign is included here.
module coulomb_fit
   use iso_fortran_env, only: dp => real64
   use ieee_arithmetic, only: ieee_is_finite
   use basis_subs, only: contracted_shell, normalized_contractions, cartesian_powers, cartesian_to_spherical
   use hermite_integrals, only: hermite, coulomb_derivatives
   implicit none
   private
   public :: metric_block, three_center_block, prepare_fit_shell, contract_fit
   type, public :: fit_shell
      real(dp), allocatable :: coef(:,:),map(:,:),exponents(:)
      integer, allocatable :: powers(:,:)
   end type
   real(dp), parameter :: pi = acos(-1.0_dp)
contains

! (P|Q) is (P 1|Q) with a constant, unnormalized second factor.
pure subroutine metric_block(left,right,a,b,spherical,block,status,axis)
   type(contracted_shell), intent(in) :: left,right
   real(dp), intent(in) :: a(3),b(3)
   logical, intent(in) :: spherical
   real(dp), allocatable, intent(out) :: block(:,:)
   integer, optional, intent(in) :: axis
   integer, intent(out) :: status
   real(dp), allocatable :: tmp(:,:,:)
   call evaluate(left,right,a,b,spherical,tmp,status,axis=axis)
   if (status == 0) block = tmp(:,1,:)
end subroutine

! (ij|P), component order and normalization as in one_electron_block.
pure subroutine three_center_block(left,right,aux,a,b,c,spherical,block,status,window,axis)
   real(dp), optional, intent(in) :: window(2)
   type(contracted_shell), intent(in) :: left,right,aux
   real(dp), intent(in) :: a(3),b(3),c(3)
   logical, intent(in) :: spherical
   real(dp), allocatable, intent(out) :: block(:,:,:)
   integer, optional, intent(in) :: axis
   integer, intent(out) :: status
   call evaluate(left,aux,a,c,spherical,block,status,right,b,window,axis)
end subroutine

pure function component_map(l,spherical) result(t)
   integer, intent(in) :: l
   logical, intent(in) :: spherical
   real(dp), allocatable :: t(:,:)
   integer :: n,i
   if (spherical) then
      t = cartesian_to_spherical(l)
   else
      n = (l+1)*(l+2)/2
      allocate(t(n,n),source=0.0_dp)
      do i=1,n
         t(i,i) = 1
      enddo
   endif
end function

pure subroutine evaluate(left,aux,a,c,spherical,block,status,right,b,window,axis)
   real(dp), optional, intent(in) :: window(2)
   type(contracted_shell), intent(in) :: left,aux
   type(contracted_shell), optional, intent(in) :: right
   real(dp), intent(in) :: a(3),c(3)
   real(dp), optional, intent(in) :: b(3)
   logical, intent(in) :: spherical
   real(dp), allocatable, intent(out) :: block(:,:,:)
   integer, optional, intent(in) :: axis
   integer, intent(out) :: status
   type(fit_shell) :: x,y,z
   real(dp) :: center_b(3)
   status=1
   if (present(right)) then
      if (.not.present(b)) return
      center_b=b
      call prepare_fit_shell(right,spherical,y,status)
      if (status/=0) return
   else
      center_b=a
      y%exponents=[0._dp]
      allocate(y%coef(1,1),source=1._dp)
      y%powers=cartesian_powers(0)
      y%map=component_map(0,spherical)
   endif
   call prepare_fit_shell(left,spherical,x,status)
   if (status/=0) return
   call prepare_fit_shell(aux,spherical,z,status)
   if (status/=0) return
   call contract_fit(x,y,z,a,center_b,c,block,status,window,axis)
end subroutine

! The packed builder reuses these immutable shell data across all triples.
pure subroutine prepare_fit_shell(basis,spherical,data,status)
   type(contracted_shell), intent(in) :: basis
   logical, intent(in) :: spherical
   type(fit_shell), intent(out) :: data
   integer, intent(out) :: status
   call normalized_contractions(basis,data%coef,status)
   if (status/=0) return
   data%exponents=basis%exponents
   data%powers=cartesian_powers(basis%l)
   data%map=component_map(basis%l,spherical)
end subroutine

pure subroutine contract_fit(left,right,aux,a,center_b,c,block,status,window,axis)
   type(fit_shell), intent(in) :: left,right,aux
   real(dp), intent(in) :: a(3),center_b(3),c(3)
   real(dp), optional, intent(in) :: window(2)
   integer, optional, intent(in) :: axis
   integer, intent(out) :: status
   real(dp), allocatable, intent(out) :: block(:,:,:)
   real(dp), allocatable :: raw(:,:,:),pair(:,:,:),mapped(:,:,:),low(:,:,:)
   real(dp) :: weight,rexp
   integer, allocatable :: raised(:,:),lowered(:,:)
   integer :: h,na,nb,nc,i,j,k,u,v,w,x,y,z
   status=1
   if (.not.all(ieee_is_finite([a,center_b,c]))) return
   status=0
   associate(ca=>left%coef,cb=>right%coef,cc=>aux%coef,beta=>right%exponents, &
             pa=>left%powers,pb=>right%powers,pc=>aux%powers,ta=>left%map,tb=>right%map,tc=>aux%map)
   na = size(ta,2)
   nb = size(tb,2)
   nc = size(tc,2)
   allocate(raw(size(pa,2),size(pb,2),size(pc,2)),pair(na,nb,size(pc,2)),mapped(na,nb,nc))
   allocate(block(na*size(ca,2),nb*size(cb,2),nc*size(cc,2)),source=0.0_dp)
   if (present(axis)) then
      if (axis<1.or.axis>3) then
         status=1
         return
      endif
      raised=pa
      lowered=pa
      raised(axis,:)=pa(axis,:)+1
      lowered(axis,:)=max(0,pa(axis,:)-1)
      allocate(low,mold=raw)
   endif
   do i=1,size(ca,1)
      do j=1,size(cb,1)
         if (present(window)) then
            rexp=left%exponents(i)*beta(j)*sum((a-center_b)**2)/(left%exponents(i)+beta(j))
            if (rexp<window(1).or.rexp>=window(2)) cycle
         endif
         do k=1,size(cc,1)
            if (present(axis)) then
               call primitive(a,center_b,c,left%exponents(i),beta(j),aux%exponents(k),raised,pb,pc,raw)
               call primitive(a,center_b,c,left%exponents(i),beta(j),aux%exponents(k),lowered,pb,pc,low)
               do h=1,size(pa,2)
                  raw(h,:,:)=2*left%exponents(i)*raw(h,:,:)-pa(axis,h)*low(h,:,:)
               enddo
            else
               call primitive(a,center_b,c,left%exponents(i),beta(j),aux%exponents(k),pa,pb,pc,raw)
            endif
            do z=1,size(pc,2)
               pair(:,:,z) = matmul(transpose(ta),matmul(raw(:,:,z),tb))
            enddo
            do y=1,nb
               mapped(:,y,:) = matmul(pair(:,y,:),tc)
            enddo
            do u=1,size(ca,2)
               x = (u-1)*na
               do v=1,size(cb,2)
                  y = (v-1)*nb
                  do w=1,size(cc,2)
                     z = (w-1)*nc
                     weight = ca(i,u)*cb(j,v)*cc(k,w)
                     associate (part => block(x+1:x+na,y+1:y+nb,z+1:z+nc))
                        part = part + weight*mapped
                     end associate
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
   if (.not. all(ieee_is_finite(block))) then
      deallocate(block)
      status = 1
   endif
   end associate
end subroutine

pure subroutine primitive(a,b,c,alpha,beta,gamma,pa,pb,pc,raw)
   real(dp), intent(in) :: a(3),b(3),c(3),alpha,beta,gamma
   integer, intent(in) :: pa(:,:),pb(:,:),pc(:,:)
   real(dp), intent(out) :: raw(:,:,:)
   real(dp), allocatable :: e(:,:,:,:),f(:,:,:),r(:,:,:),h(:,:)
   real(dp) :: p,center(3),prefactor
   integer :: la,lb,lc,n,i,j,k,d,u,v,x,y,z,limit(3)

   la = maxval(sum(pa,dim=1))
   lb = sum(pb(:,1))
   lc = sum(pc(:,1))
   n = la+lb+lc
   p = alpha+beta
   center = a+(beta/p)*(b-a)
   prefactor = 2*pi**2.5_dp/(p*gamma*sqrt(p+gamma))*exp(-(alpha/p)*beta*sum((a-b)**2))
   raw = 0
   if (prefactor <= 0) return
   allocate(e(-1:la+lb+1,0:la,0:lb,3),f(-1:lc+1,0:lc,0:0),r(0:n,0:n,0:n),h(0:n,3))
   do d=1,3
      call hermite(la,lb,center(d)-a(d),center(d)-b(d),p,e(:,:,:,d))
   enddo
   call hermite(lc,0,0.0_dp,0.0_dp,gamma,f)
   call coulomb_derivatives((p/(p+gamma))*gamma,center-c,r)
   ! Differentiation on the auxiliary center reverses the sign of each
   ! odd Hermite order. Combine derivatives along each axis before summing.
   f(1:lc:2,:,0) = -f(1:lc:2,:,0)
   do k=1,size(pc,2)
      do j=1,size(pb,2)
         do i=1,size(pa,2)
            limit = pa(:,i)+pb(:,j)+pc(:,k)
            h = 0
            do d=1,3
               do v=0,pc(d,k)
                  do u=0,pa(d,i)+pb(d,j)
                     h(u+v,d) = h(u+v,d) + e(u,pa(d,i),pb(d,j),d)*f(v,pc(d,k),0)
                  enddo
               enddo
            enddo
            do z=0,limit(3)
               do y=0,limit(2)
                  do x=0,limit(1)
                     raw(i,j,k) = raw(i,j,k) + h(x,1)*h(y,2)*h(z,3)*r(x,y,z)
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
   raw = prefactor*raw
end subroutine
end module coulomb_fit

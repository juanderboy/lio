! Derivative of the stationary spherical PBE/RI-J energy, in Eh/bohr.
module shell_gradient
   use iso_c_binding, only: c_signed_char
   use ieee_arithmetic, only: ieee_is_finite
   use shell_model, only: dp,shell,grid_values,xc_tile,local_shells
   use shell_solver, only: xc
   use one_electron, only: one_electron_block
   use coulomb_fit, only: metric_block,three_center_block
   implicit none
   private
   public :: spherical_gradient
contains
   subroutine spherical_gradient(orb,aux,tiles,xyz,z,charges,p,h,j,vx,fit,cut,points,weights,owner,raw,grad)
      type(shell), intent(in) :: orb(:),aux(:)
      type(xc_tile), allocatable, intent(in) :: tiles(:)
      type(shell), allocatable :: local(:)
      real(dp), allocatable :: local_p(:,:,:)
      real(dp), intent(in) :: charges(:)
      integer, intent(in) :: z(:),owner(:)
      real(dp), intent(in) :: xyz(:,:),p(:,:,:),h(:,:),j(:,:),vx(:,:,:),fit(:),cut,points(:,:),weights(:),raw(:)
      real(dp), intent(out) :: grad(:,:)
      real(dp), allocatable :: density(:,:),w(:,:),pair(:,:,:),three(:,:,:),two(:,:)
      real(dp) :: delta(3),value,charge(1),window(2)
      integer :: i,b,k,d,stat,l,ia,ib
      density=sum(p,dim=3)
      allocate(w(size(h,1),size(h,2)),source=0._dp)
      ! At stationarity the energy-weighted density is the sum of P_s F_s P_s.
      do k=1,2
         w=w+matmul(p(:,:,k),matmul(h+j+vx(:,:,k),p(:,:,k)))
      enddo
      grad=0
      do i=1,size(charges)
         do b=1,min(i-1,size(z))
            delta=xyz(:,i)-xyz(:,b)
            delta=-charges(i)*charges(b)*delta/norm2(delta)**3
            grad(:,i)=grad(:,i)+delta
            grad(:,b)=grad(:,b)-delta
         enddo
      enddo
      window=[0._dp,cut]
      ! Ordered pairs account for derivatives on either orbital. Translation
      ! invariance gives the opposite response on each potential or fit site.
      !$omp parallel do schedule(dynamic) reduction(+:grad) &
      !$omp private(b,k,d,l,ia,ib,stat,value,charge,pair,three)
      do i=1,size(orb)
         do b=1,size(orb)
            associate(a=>orb(i),q=>orb(b))
               ! Shell atom IDs use the zero-based grid convention.
               ia=a%atom+1
               ib=q%atom+1
               associate(rho=>density(a%first:a%last,q%first:q%last),ew=>w(a%first:a%last,q%first:q%last))
                  do d=1,3
                     do k=1,size(charges)
                        if (k==ia.and.k/=1) cycle
                        charge=charges(k)
                        call one_electron_block(a%basis,q%basis,a%center,q%center,xyz(:,k:k),charge,1,.true.,pair,stat,d)
                        if (stat/=0) error stop "invalid one-electron derivative"
                        if (k==1.and.ia/=ib) grad(d,ia)=grad(d,ia)+2*sum(rho*pair(:,:,2)-ew*pair(:,:,1))
                        if (k==ia) cycle
                        value=2*sum(rho*pair(:,:,3))
                        grad(d,ia)=grad(d,ia)+value
                        grad(d,k)=grad(d,k)-value
                     enddo
                     ! Reject entire orbital pairs before visiting every auxiliary.
                     if (minval(a%basis%exponents)*minval(q%basis%exponents)*sum((a%center-q%center)**2) &
                         >=cut*(minval(a%basis%exponents)+minval(q%basis%exponents))) cycle
                     do k=1,size(aux)
                        associate(c=>aux(k))
                           if (ia==c%atom+1) cycle
                           call three_center_block(a%basis,q%basis,c%basis,a%center,q%center,c%center,.true., &
                                                   three,stat,window,d)
                           if (stat/=0) error stop "invalid three-center derivative"
                           value=0
                           do l=c%first,c%last
                              value=value+2*fit(l)*sum(rho*three(:,:,l-c%first+1))
                           enddo
                           grad(d,ia)=grad(d,ia)+value
                           grad(d,c%atom+1)=grad(d,c%atom+1)-value
                        end associate
                     enddo
                  enddo
               end associate
            end associate
         enddo
      enddo
      !$omp end parallel do
      ! -1/2 c^T dG c, with both sides of the symmetric metric included.
      do i=1,size(aux)
         do b=1,i-1
            associate(a=>aux(i),q=>aux(b))
               if (a%atom==q%atom) cycle
               do d=1,3
                  call metric_block(a%basis,q%basis,a%center,q%center,.true.,two,stat,d)
                  if (stat/=0) error stop "invalid metric derivative"
                  value=dot_product(fit(a%first:a%last),matmul(two,fit(q%first:q%last)))
                  grad(d,a%atom+1)=grad(d,a%atom+1)-value
                  grad(d,q%atom+1)=grad(d,q%atom+1)+value
               enddo
            end associate
         enddo
      enddo
      if (allocated(tiles)) then
         do k=1,size(tiles)
            associate(t=>tiles(k))
               if (size(t%ao)==0) cycle
               call local_shells(orb,t,local)
               local_p=p(t%ao,t%ao,:)
               do i=t%lo,t%hi,512
                  b=min(i+511,t%hi)
                  call xc_gradient(local,xyz,z,local_p,points(:,i:b),weights(i:b),owner(i:b),raw(i:b),grad)
               enddo
            end associate
         enddo
      else
         do i=1,size(weights),512
            b=min(i+511,size(weights))
            call xc_gradient(orb,xyz,z,p,points(:,i:b),weights(i:b),owner(i:b),raw(i:b),grad)
         enddo
      endif
      if (.not.all(ieee_is_finite(grad))) error stop "nonfinite spherical gradient"
   end subroutine

   subroutine xc_gradient(orb,xyz,z,p,points,weights,owner,raw,grad)
      type(shell), intent(in) :: orb(:)
      integer, intent(in) :: z(:),owner(:)
      real(dp), intent(in) :: xyz(:,:),p(:,:,:),points(:,:),weights(:),raw(:)
      real(dp), intent(inout) :: grad(:,:)
      real(dp), allocatable :: ao(:,:,:),hess(:,:,:,:),rho(:,:,:),v(:,:,:),deriv(:,:,:),local(:)
      real(dp), allocatable :: work(:,:),proj(:,:),response(:,:)
      integer(c_signed_char) :: mask(0,0)
      integer :: n,m,i,k,d,s,a,b
      real(dp) :: exc,value
      n=size(weights)
      m=size(p,1)
      allocate(ao(n,m,0:3),hess(n,m,3,3),rho(4,n,2),v(m,m,2),deriv(4,n,2),local(n),proj(n,m),response(n,m))
      call grid_values(orb,points,ao,mask,hess)
      call xc(ao,weights,p,rho,exc,v,deriv,local)
      do s=1,2
         work=2*matmul(ao(:,:,0),p(:,:,s))
         do i=1,m
            proj(:,i)=sum(ao(:,i,1:3)*transpose(deriv(2:4,:,s)),dim=2)
         enddo
         proj=2*matmul(proj,p(:,:,s))
         do i=1,m
            proj(:,i)=proj(:,i)+deriv(1,:,s)*work(:,i)
         enddo
         do d=1,3
            response=proj*ao(:,:,d)
            do k=1,3
               do i=1,m
                  response(:,i)=response(:,i)+work(:,i)*deriv(k+1,:,s)*hess(:,i,d,k)
               enddo
            enddo
            do a=1,size(orb)
               b=orb(a)%atom+1
               do i=1,n
                  if (owner(i)==b) cycle
                  value=sum(response(i,orb(a)%first:orb(a)%last))
                  grad(d,b)=grad(d,b)-value
                  grad(d,owner(i))=grad(d,owner(i))+value
               enddo
            enddo
         enddo
      enddo
      do i=1,n
         call weight_gradient(xyz,z,points(:,i),owner(i),raw(i)*local(i),grad)
      enddo
   end subroutine

   ! Differentiate normalized Becke products without division by cell
   ! factors, which may vanish even when their derivatives contribute.
   subroutine weight_gradient(xyz,z,point,home,scale,grad)
      use garcha_mod, only: rm2
      integer, intent(in) :: z(:),home
      real(dp), intent(in) :: xyz(:,:),point(3),scale
      real(dp), intent(inout) :: grad(:,:)
      real(dp) :: r(size(z)),unit(3,size(z)),prod(size(z)),cell(size(z)),partial(size(z),size(z))
      real(dp) :: x,u,du,c,mu,dist,suffix,total,coef,delta(3)
      integer :: a,b,k
      if (scale==0) return
      do a=1,size(z)
         unit(:,a)=point-xyz(:,a)
         r(a)=norm2(unit(:,a))
         if (r(a)==0) error stop "undefined grid derivative at nucleus"
         unit(:,a)=unit(:,a)/r(a)
      enddo
      do a=1,size(z)
         prod(a)=1
         do b=1,size(z)
            if (a==b) cycle
            dist=norm2(xyz(:,a)-xyz(:,b))
            mu=(r(a)-r(b))/dist
            x=rm2(z(a))/rm2(z(b))
            x=(x-1)/(x+1)
            c=x/(x*x-1)
            u=mu+c*(1-mu*mu)
            du=1-2*c*mu
            do k=1,3
               du=du*1.5_dp*(1-u*u)
               u=1.5_dp*u-0.5_dp*u**3
            enddo
            cell(b)=0.5_dp*(1-u)
            partial(a,b)=-0.5_dp*prod(a)*du/dist
            prod(a)=prod(a)*cell(b)
         enddo
         suffix=1
         do b=size(z),1,-1
            if (a==b) cycle
            partial(a,b)=partial(a,b)*suffix
            suffix=suffix*cell(b)
         enddo
      enddo
      total=sum(prod)
      if (total==0) error stop "undefined Becke partition"
      do a=1,size(z)
         do b=1,size(z)
            if (a==b) cycle
            coef=scale/total*(merge(1._dp,0._dp,a==home)-prod(home)/total)*partial(a,b)
            delta=xyz(:,a)-xyz(:,b)
            delta=delta*((r(a)-r(b))/sum(delta**2))
            grad(:,a)=grad(:,a)-coef*(unit(:,a)+delta)
            grad(:,b)=grad(:,b)+coef*(unit(:,b)+delta)
            grad(:,home)=grad(:,home)+coef*(unit(:,a)-unit(:,b))
         enddo
      enddo
   end subroutine
end module

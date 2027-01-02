! Derivative of the stationary spherical PBE/RI-J energy, in Eh/bohr.
module shell_gradient
   use iso_c_binding, only: c_signed_char
   use ieee_arithmetic, only: ieee_is_finite
   use shell_model, only: dp,shell,grid_values,xc_tile,local_shells
   use shell_solver, only: xc
   use one_electron, only: one_electron_block
   use coulomb_fit, only: metric_block
   use basis_subs, only: normalized_contractions,cartesian_powers,cartesian_to_spherical
   use hermite_integrals, only: hermite,coulomb_derivatives,coulomb_batch
   use omp_lib, only: omp_get_wtime,omp_in_parallel
   implicit none
   private
   public :: spherical_gradient, xc_gradient, becke_geometry, becke_pair
   real(dp), parameter :: pi=acos(-1._dp)
   integer, parameter :: site_block=64
   type becke_pair
      real(dp) :: distance,asymmetry,vector(3)
   end type
   type fit_source
      integer :: atom,l
      real(dp) :: gamma
      integer, allocatable :: shift(:,:)
      real(dp), allocatable :: weight(:)
   end type
contains
   ! Precontract the fitted density once. An auxiliary primitive is a
   ! distribution of Hermite charges, with odd orders negated on the ket.
   subroutine prepare_fit(aux,fit,sources)
      type(shell), intent(in) :: aux(:)
      real(dp), intent(in) :: fit(:)
      type(fit_source), allocatable, intent(out) :: sources(:)
      real(dp), allocatable :: c(:,:),t(:,:),v(:),e(:,:,:),w(:,:,:)
      integer, allocatable :: power(:,:)
      integer :: i,j,k,l,m,a,b,x,y,z,stat,idx
      m=0
      do i=1,size(aux)
         m=m+size(aux(i)%basis%exponents)
      enddo
      allocate(sources(m))
      m=0
      do i=1,size(aux)
         associate(q=>aux(i))
            l=q%basis%l
            call normalized_contractions(q%basis,c,stat)
            if (stat/=0) error stop "invalid auxiliary contraction"
            t=cartesian_to_spherical(l)
            power=cartesian_powers(l)
            allocate(e(-1:l+1,0:l,0:0),w(0:l,0:l,0:l))
            do j=1,size(c,1)
               m=m+1
               associate(src=>sources(m))
                  src%atom=q%atom+1
                  src%gamma=q%basis%exponents(j)
                  src%l=l
                  call hermite(l,0,0._dp,0._dp,src%gamma,e)
                  e(1:l:2,:,0)=-e(1:l:2,:,0)
                  v=matmul(t,matmul(reshape(fit(q%first:q%last),[size(t,2),size(c,2)]),c(j,:)))
                  w=0
                  do k=1,size(v)
                     a=power(1,k)
                     b=power(2,k)
                     do z=0,power(3,k)
                        do y=0,b
                           do x=0,a
                              w(x,y,z)=w(x,y,z)+v(k)*e(x,a,0)*e(y,b,0)*e(z,power(3,k),0)
                           enddo
                        enddo
                     enddo
                  enddo
                  idx=count(w/=0)
                  allocate(src%shift(3,idx),src%weight(idx))
                  idx=0
                  do z=0,l
                     do y=0,l-z
                        do x=0,l-z-y
                           if (w(x,y,z)==0) cycle
                           idx=idx+1
                           src%shift(:,idx)=[x,y,z]
                           src%weight(idx)=w(x,y,z)*pi**1.5_dp/src%gamma
                        enddo
                     enddo
                  enddo
               end associate
            enddo
            deallocate(e,w)
         end associate
      enddo
   end subroutine

   ! Keep site order for the center sums. Each OpenMP worker owns its
   ! gradient and this small buffer, independent of the number of MM sites.
   subroutine site_batch(p,center,xyz,charges,dw,n,acc,grad)
      integer, intent(in) :: n
      real(dp), intent(in) :: p,center(3),xyz(:,:),charges(:),dw(:,0:,0:,0:)
      real(dp), intent(inout) :: acc(6),grad(:,:)
      integer, parameter :: block=site_block
      real(dp) :: r(block,0:n,0:n,0:n),pc(block,3),g(block,6),v(6)
      integer :: lo,count,d,x,y,z,i,site
      do lo=1,size(charges),block
         count=min(block,size(charges)-lo+1)
         do d=1,3
            pc(:count,d)=center(d)-xyz(d,lo:lo+count-1)
         enddo
         call coulomb_batch(p,pc(:count,:),r(:count,:,:,:))
         g=0
         do z=0,n
            do y=0,n-z
               do x=0,n-z-y
                  do d=1,6
                     g(:count,d)=g(:count,d)+dw(d,x,y,z)*r(:count,x,y,z)
                  enddo
               enddo
            enddo
         enddo
         do i=1,count
            site=lo+i-1
            if (charges(site)==0) cycle
            v=-charges(site)*g(i,:)
            acc=acc+v
            grad(:,site)=grad(:,site)-v(:3)-v(4:)
         enddo
      enddo
   end subroutine

   ! Like intsolG, traverse one triangle of orbital pairs and prepare
   ! primitive products outside the site loop. Both center derivatives
   ! share one Coulomb recurrence. Translation gives the site derivative.
   subroutine pair_gradient(a,b,scale,rho,xyz,charges,sources,cut,grad,last_scalar)
      integer, intent(in) :: last_scalar
      type(shell), intent(in) :: a,b
      type(fit_source), intent(in) :: sources(:)
      real(dp), intent(in) :: scale,rho(:,:),xyz(:,:),charges(:),cut
      real(dp), intent(inout) :: grad(:,:)
      real(dp), allocatable :: ca(:,:),cb(:,:),ta(:,:),tb(:,:),cart(:,:),e(:,:,:,:),dw(:,:,:,:),r(:,:,:)
      real(dp) :: alpha,beta,p,center(3),rexp,factor,weight,da(3),db(3),base(3),g(6),acc(6),gamma,other
      integer, allocatable :: pa(:,:),pb(:,:)
      integer :: ia,ib,la,lb,n,maxn,stat,i,j,u,v,lo,ro,h,k,d,x,y,z,t(3),l,m,q,site,order,sx,sy,sz
      ia=a%atom+1
      ib=b%atom+1
      la=a%basis%l
      lb=b%basis%l
      n=la+lb+1
      maxn=n+maxval(sources%l)
      call normalized_contractions(a%basis,ca,stat)
      if (stat/=0) error stop "invalid left contraction"
      call normalized_contractions(b%basis,cb,stat)
      if (stat/=0) error stop "invalid right contraction"
      pa=cartesian_powers(la)
      pb=cartesian_powers(lb)
      ta=cartesian_to_spherical(la)
      tb=cartesian_to_spherical(lb)
      allocate(cart(size(pa,2),size(pb,2)),e(-1:n+2,0:la+1,0:lb+1,3),dw(6,0:n,0:n,0:n),r(0:maxn,0:maxn,0:maxn))
      do j=1,size(cb,1)
         beta=b%basis%exponents(j)
         do i=1,size(ca,1)
            alpha=a%basis%exponents(i)
            p=alpha+beta
            rexp=alpha*beta*sum((a%center-b%center)**2)/p
            factor=scale*2*pi/p*exp(-rexp)
            if (factor==0) cycle
            center=a%center+(beta/p)*(b%center-a%center)
            cart=0
            do v=1,size(cb,2)
               ro=(v-1)*size(tb,2)
               do u=1,size(ca,2)
                  lo=(u-1)*size(ta,2)
                  cart=cart+ca(i,u)*cb(j,v)*matmul(ta,matmul( &
                     rho(lo+1:lo+size(ta,2),ro+1:ro+size(tb,2)),transpose(tb)))
               enddo
            enddo
            do d=1,3
               call hermite(la+1,lb+1,center(d)-a%center(d),center(d)-b%center(d),p,e(:,:,:,d))
            enddo
            ! Contract the density before looping over nuclei, MM and RI sites.
            dw=0
            do k=1,size(pb,2)
               do h=1,size(pa,2)
                  weight=factor*cart(h,k)
                  if (weight==0) cycle
                  do z=0,pa(3,h)+pb(3,k)+1
                     do y=0,pa(2,h)+pb(2,k)+1
                        do x=0,pa(1,h)+pb(1,k)+1
                           if (x+y+z>n) cycle
                           t=[x,y,z]
                           do d=1,3
                              l=pa(d,h)
                              m=pb(d,k)
                              q=t(d)
                              base(d)=e(q,l,m,d)
                              da(d)=2*alpha*e(q,l+1,m,d)-l*e(q,max(0,l-1),m,d)
                              db(d)=2*beta*e(q,l,m+1,d)-m*e(q,l,max(0,m-1),d)
                           enddo
                           do d=1,3
                              other=weight*base(mod(d,3)+1)*base(mod(d+1,3)+1)
                              dw(d,x,y,z)=dw(d,x,y,z)+other*da(d)
                              dw(d+3,x,y,z)=dw(d+3,x,y,z)+other*db(d)
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
            enddo
            acc=0
            do site=1,last_scalar
               if (charges(site)==0.or.(ia==ib.and.site==ia)) cycle
               call coulomb_derivatives(p,center-xyz(:,site),r(:n,:n,:n))
               g=0
               do z=0,n
                  do y=0,n-z
                     do x=0,n-z-y
                        g=g+dw(:,x,y,z)*r(x,y,z)
                     enddo
                  enddo
               enddo
               g=-charges(site)*g
               acc=acc+g
               grad(:,site)=grad(:,site)-g(:3)-g(4:)
            enddo
            if (last_scalar<size(charges)) then
               call site_batch(p,center,xyz(:,last_scalar+1:),charges(last_scalar+1:),dw,n,acc,grad(:,last_scalar+1:))
            endif
            ! Apply the same primitive window as the forward RI-J build.
            ! Nuclear and external attraction above are unscreened in LIO.
            if (rexp<cut) then
               do k=1,size(sources)
                  associate(src=>sources(k))
                     site=src%atom
                     if (ia==ib.and.site==ia) cycle
                     gamma=src%gamma
                     order=n+src%l
                     call coulomb_derivatives((p/(p+gamma))*gamma,center-xyz(:,site),r(:order,:order,:order))
                     g=0
                     do z=0,n
                        do y=0,n-z
                           do x=0,n-z-y
                              weight=0
                              do h=1,size(src%weight)
                                 sx=x+src%shift(1,h)
                                 sy=y+src%shift(2,h)
                                 sz=z+src%shift(3,h)
                                 weight=weight+src%weight(h)*r(sx,sy,sz)
                              enddo
                              g=g+dw(:,x,y,z)*weight
                           enddo
                        enddo
                     enddo
                     g=g/sqrt(p+gamma)
                     acc=acc+g
                     grad(:,site)=grad(:,site)-g(:3)-g(4:)
                  end associate
               enddo
            endif
            grad(:,ia)=grad(:,ia)+acc(:3)
            grad(:,ib)=grad(:,ib)+acc(4:)
         enddo
      enddo
   end subroutine

   subroutine spherical_gradient(orb,aux,tiles,xyz,z,charges,p,h,j,vx,fit,cut,points,weights,owner,raw,grad,workers,timing)
      integer, optional, intent(in) :: workers
      real(dp), optional, intent(out) :: timing(3)
      integer :: nt,last_scalar
      type(shell), intent(in) :: orb(:),aux(:)
      type(xc_tile), allocatable, intent(in) :: tiles(:)
      type(shell), allocatable :: local(:)
      real(dp), allocatable :: local_p(:,:,:)
      real(dp), intent(in) :: charges(:)
      integer, intent(in) :: z(:),owner(:)
      real(dp) :: tile_grad(3,size(z))
      real(dp), intent(in) :: xyz(:,:),p(:,:,:),h(:,:),j(:,:),vx(:,:,:),fit(:),cut,points(:,:),weights(:),raw(:)
      real(dp), intent(out) :: grad(:,:)
      real(dp), allocatable :: density(:,:),w(:,:),pair(:,:,:),two(:,:)
      real(dp) :: delta(3),value,started,after_pairs,after_metric
      character(8) :: trace
      type(fit_source), allocatable :: sources(:)
      type(becke_pair), allocatable :: geometry(:,:)
      integer :: i,b,k,d,stat,ia,ib
      call get_environment_variable("LIO_SPHERICAL_TRACE",trace)
      started=omp_get_wtime()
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
      ! Keep small embeddings on the original scalar path.
      last_scalar=size(charges)
      if (size(charges)-size(z)>=site_block) last_scalar=size(z)
      call prepare_fit(aux,fit,sources)
      !$omp parallel do schedule(dynamic) reduction(+:grad) private(b,d,ia,ib,stat,pair)
      do i=1,size(orb)
         do b=1,size(orb)
            associate(a=>orb(i),q=>orb(b))
               ia=a%atom+1
               ib=q%atom+1
               associate(rho=>density(a%first:a%last,q%first:q%last),ew=>w(a%first:a%last,q%first:q%last))
                  if (b<=i) call pair_gradient(a,q,merge(1._dp,2._dp,b==i),rho,xyz,charges,sources,cut,grad,last_scalar)
                  ! Overlap and kinetic derivatives need no electrostatic sites.
                  if (ia==ib) cycle
                  do d=1,3
                     call one_electron_block(a%basis,q%basis,a%center,q%center,xyz(:,:0),charges(:0),0,.true.,pair,stat,d)
                     if (stat/=0) error stop "invalid one-electron derivative"
                     grad(d,ia)=grad(d,ia)+2*sum(rho*pair(:,:,2)-ew*pair(:,:,1))
                  enddo
               end associate
            end associate
         enddo
      enddo
      !$omp end parallel do
      after_pairs=omp_get_wtime()
      ! -1/2 c^T dG c, with both sides of the symmetric metric included.
      !$omp parallel do schedule(dynamic) reduction(+:grad) private(b,ia,ib,d,two,stat,value)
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
      !$omp end parallel do
      after_metric=omp_get_wtime()
      if (trace=="1") print '(a,2f12.3)',"Gradient pairs / metric seconds ",after_pairs-started,after_metric-after_pairs
      call becke_geometry(xyz,z,geometry)
      if (allocated(tiles)) then
         nt=1
         if (present(workers)) nt=max(1,workers)
         ! Each tile touches only QM centers. Merge in grid order.
         !$omp parallel do if(nt>1) num_threads(nt) schedule(dynamic,1) ordered private(local,local_p,i,b,tile_grad)
         do k=1,size(tiles)
            tile_grad=0
            associate(t=>tiles(k))
               if (size(t%ao)==0) cycle
               call local_shells(orb,t,local)
               local_p=p(t%ao,t%ao,:)
               do i=t%lo,t%hi,512
                  b=min(i+511,t%hi)
                  if (nt>1) then
                     call xc_gradient(local,xyz,geometry,local_p,points(:,i:b),weights(i:b),owner(i:b),raw(i:b),tile_grad)
                  else
                     call xc_gradient(local,xyz,geometry,local_p,points(:,i:b),weights(i:b),owner(i:b),raw(i:b),grad)
                  endif
               enddo
            end associate
            !$omp ordered
            if (nt>1) grad(:,:size(z))=grad(:,:size(z))+tile_grad
            !$omp end ordered
         enddo
         !$omp end parallel do
      else
         do i=1,size(weights),512
            b=min(i+511,size(weights))
            call xc_gradient(orb,xyz,geometry,p,points(:,i:b),weights(i:b),owner(i:b),raw(i:b),grad)
         enddo
      endif
      if (present(timing)) timing=[after_pairs-started,after_metric-after_pairs,omp_get_wtime()-after_metric]
      if (trace=="1") print '(a,f12.3)',"Gradient XC seconds ",omp_get_wtime()-after_metric
      if (.not.all(ieee_is_finite(grad))) error stop "nonfinite spherical gradient"
   end subroutine

   subroutine xc_gradient(orb,xyz,geometry,p,points,weights,owner,raw,grad,partition_grad)
      real(dp), optional, intent(inout) :: partition_grad(:,:)
      type(shell), intent(in) :: orb(:)
      type(becke_pair), intent(in) :: geometry(:,:)
      integer, intent(in) :: owner(:)
      real(dp), intent(in) :: xyz(:,:),p(:,:,:),points(:,:),weights(:),raw(:)
      real(dp), intent(inout) :: grad(:,:)
      real(dp), allocatable :: ao(:,:,:),hess(:,:,:,:),rho(:,:,:),deriv(:,:,:),local(:)
      real(dp), allocatable :: projected(:,:,:),proj(:,:),response(:,:),weight_grad(:,:)
      integer(c_signed_char) :: mask(0,0)
      integer :: n,m,i,k,d,s,a,b
      real(dp) :: exc,value
      n=size(weights)
      m=size(p,1)
      allocate(ao(n,m,0:3),hess(n,m,3,3),rho(4,n,2),deriv(4,n,2),local(n))
      allocate(projected(n,m,2),proj(n,m),response(n,m))
      call grid_values(orb,points,ao,mask,hess)
      ! Reuse AO times density. Forces need the PBE partials, not another Fock matrix.
      call xc(ao,weights,p,rho,exc,partials=deriv,local=local,projected=projected)
      do s=1,2
         associate(work=>projected(:,:,s))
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
         end associate
      enddo
      ! Only QM atoms enter the partition. Keep the MM array out of the reduction.
      allocate(weight_grad(3,size(geometry,1)),source=0._dp)
      !$omp parallel do schedule(static) reduction(+:weight_grad) if(.not.omp_in_parallel().and.n*size(geometry)>50000)
      do i=1,n
         call weight_gradient(xyz,geometry,points(:,i),owner(i),raw(i)*local(i),weight_grad)
      enddo
      !$omp end parallel do
      if (present(partition_grad)) partition_grad=partition_grad+weight_grad
      grad(:,:size(geometry,1))=grad(:,:size(geometry,1))+weight_grad
   end subroutine

   ! As in the Cartesian PBE kernels, prepare all site-pair constants once.
   subroutine becke_geometry(xyz,z,geometry)
      use garcha_mod, only: rm2
      real(dp), intent(in) :: xyz(:,:)
      integer, intent(in) :: z(:)
      type(becke_pair), allocatable, intent(out) :: geometry(:,:)
      real(dp) :: x,delta(3)
      integer :: a,b
      allocate(geometry(size(z),size(z)))
      do a=1,size(z)
         do b=1,size(z)
            if (a==b) cycle
            delta=xyz(:,a)-xyz(:,b)
            x=rm2(z(a))/rm2(z(b))
            x=(x-1)/(x+1)
            geometry(b,a)%distance=norm2(delta)
            geometry(b,a)%asymmetry=x/(x*x-1)
            geometry(b,a)%vector=delta/sum(delta**2)
         enddo
      enddo
   end subroutine

   ! Differentiate normalized Becke products without division by cell
   ! factors, which may vanish even when their derivatives contribute.
   subroutine weight_gradient(xyz,geometry,point,home,scale,grad)
      type(becke_pair), intent(in) :: geometry(:,:)
      integer, intent(in) :: home
      real(dp), intent(in) :: xyz(:,:),point(3),scale
      real(dp), intent(inout) :: grad(:,:)
      real(dp) :: r(size(geometry,1)),unit(3,size(geometry,1)),prod(size(geometry,1)),cell(size(geometry,1))
      real(dp) :: partial(size(geometry,1),size(geometry,1))
      real(dp) :: u,du,c,mu,dist,suffix,total,coef,delta(3)
      integer :: a,b,k
      if (scale==0) return
      do a=1,size(geometry,1)
         unit(:,a)=point-xyz(:,a)
         r(a)=norm2(unit(:,a))
         if (r(a)==0) error stop "undefined grid derivative at nucleus"
         unit(:,a)=unit(:,a)/r(a)
      enddo
      do a=1,size(geometry,1)
         prod(a)=1
         do b=1,size(geometry,1)
            if (a==b) cycle
            dist=geometry(b,a)%distance
            mu=(r(a)-r(b))/dist
            c=geometry(b,a)%asymmetry
            u=mu+c*(1-mu*mu)
            du=1-2*c*mu
            do k=1,3
               du=du*1.5_dp*(1-u*u)
               u=1.5_dp*u-0.5_dp*u**3
            enddo
            cell(b)=0.5_dp*(1-u)
            partial(b,a)=-0.5_dp*prod(a)*du/dist
            prod(a)=prod(a)*cell(b)
         enddo
         suffix=1
         do b=size(geometry,1),1,-1
            if (a==b) cycle
            partial(b,a)=partial(b,a)*suffix
            suffix=suffix*cell(b)
         enddo
      enddo
      total=sum(prod)
      if (total==0) error stop "undefined Becke partition"
      do a=1,size(geometry,1)
         do b=1,size(geometry,1)
            if (a==b) cycle
            coef=scale/total*(merge(1._dp,0._dp,a==home)-prod(home)/total)*partial(b,a)
            if (coef==0) cycle
            delta=geometry(b,a)%vector*(r(a)-r(b))
            grad(:,a)=grad(:,a)-coef*(unit(:,a)+delta)
            grad(:,b)=grad(:,b)+coef*(unit(:,b)+delta)
            grad(:,home)=grad(:,home)+coef*(unit(:,a)-unit(:,b))
         enddo
      enddo
   end subroutine
end module

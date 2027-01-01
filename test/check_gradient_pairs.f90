! Fixed-density check of the spherical one-electron and RI-J gradients.
! Use an empty grid to isolate the shell kernels from SCF and XC errors.
program check_gradient_pairs
   use shell_model, only: dp,shell,xc_tile
   use shell_gradient, only: spherical_gradient
   use one_electron, only: one_electron_block
   use coulomb_fit, only: metric_block,three_center_block
   use garcha_mod, only: rm2
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: n=32, m=50, ns=5
   type(shell) :: orb(4),aux(5)
   type(xc_tile), allocatable :: tiles(:)
   integer :: i,j,d,k,owner(0),z(3)
   real(dp) :: xyz(3,ns),charge(ns),p(n,n,2),zero(n,n),vx(n,n,2),fit(m),grad(3,ns),fd(3,ns)
   real(dp) :: points(3,0),empty(0),shift(3,ns),cut,error
   real(dp) :: sites(3,68),charges(68),batched(3,68)
   real(dp), parameter :: step=1.d-5

   z=[1,6,8]
   rm2=1
   xyz=reshape([0.d0,0.d0,0.d0,1.2d0,-.6d0,1.d0,-1.8d0,.3d0,.7d0, &
                4.d0,-3.d0,.4d0,1.d0,3.d0,-2.d0],[3,ns])
   charge=[real(z,dp),.45_dp,-.32_dp]
   call make_shells(orb)
   call make_shells(aux)
   do j=1,n
      do i=1,n
         p(i,j,:)=.01_dp*cos(real(i+j,dp))
      enddo
   enddo
   fit=[(.03_dp*sin(real(k,dp)),k=1,m)]
   zero=0
   vx=0
   do k=1,2
      cut=merge(3.5_dp,24._dp,k==1)
      call spherical_gradient(orb,aux,tiles,xyz,z,charge,p,zero,zero,vx,fit,cut,points,empty,owner,empty,grad)
      ! Pad with zero charges, placing the last site in a partial block.
      sites=5._dp
      charges=0
      sites(:,:4)=xyz(:,:4)
      charges(:4)=charge(:4)
      sites(:,68)=xyz(:,5)
      charges(68)=charge(5)
      call spherical_gradient(orb,aux,tiles,sites,z,charges,p,zero,zero,vx,fit,cut,points,empty,owner,empty,batched)
      if (.not.all(ieee_is_finite(batched))) error stop "nonfinite MM derivative"
      if (maxval(abs(batched(:,[1,2,3,4,68])-grad))>1.d-11.or.any(batched(:,5:67)/=0)) &
         error stop "batched MM gradient mismatch"
      do i=1,ns
         do d=1,3
            shift=0
            shift(d,i)=step
            fd(d,i)=(energy(xyz+shift)-energy(xyz-shift))/(2*step)
         enddo
      enddo
      error=maxval(abs(fd-grad))
      print *, "RI cutoff, max error",cut,error
      if (.not.all(ieee_is_finite(fd)).or.error>2.d-8) error stop "pair gradient mismatch"
      if (maxval(abs(sum(grad,dim=2)))>1.d-10) error stop "translation mismatch"
   enddo
contains
   subroutine make_shells(blocks)
      type(shell), intent(out) :: blocks(:)
      integer :: a,first
      first=1
      do a=1,size(blocks)
         associate(q=>blocks(a))
            q%atom=mod(a-1,3)
            q%center=xyz(:,q%atom+1)
            q%basis%l=a-1
            q%basis%exponents=[.38_dp,1.75_dp]
            q%basis%coefficients=reshape([.9_dp,.2_dp,-.3_dp,.7_dp],[2,2])
            q%first=first
            q%last=first+2*(2*a-1)-1
            first=q%last+1
         end associate
      enddo
   end subroutine

   function energy(pos) result(val)
      real(dp), intent(in) :: pos(3,ns)
      real(dp), allocatable :: pair(:,:,:),three(:,:,:),metric(:,:)
      real(dp) :: val,density(n,n)
      integer :: a,b,c,l,stat
      density=sum(p,dim=3)
      val=0
      do a=1,ns
         do b=1,min(a-1,size(z))
            val=val+charge(a)*charge(b)/norm2(pos(:,a)-pos(:,b))
         enddo
      enddo
      do a=1,size(orb)
         do b=1,size(orb)
            associate(left=>orb(a),right=>orb(b))
               associate(rho=>density(left%first:left%last,right%first:right%last), &
                         ra=>pos(:,left%atom+1),rb=>pos(:,right%atom+1))
                  call one_electron_block(left%basis,right%basis,ra,rb,pos,charge,size(z),.true.,pair,stat)
                  if (stat/=0) error stop "one-electron block"
                  val=val+sum(rho*sum(pair(:,:,2:4),dim=3))
                  do c=1,size(aux)
                     call three_center_block(left%basis,right%basis,aux(c)%basis,ra,rb,pos(:,aux(c)%atom+1), &
                                             .true.,three,stat,[0._dp,cut])
                     if (stat/=0) error stop "three-center block"
                     do l=aux(c)%first,aux(c)%last
                        val=val+fit(l)*sum(rho*three(:,:,l-aux(c)%first+1))
                     enddo
                  enddo
               end associate
            end associate
         enddo
      enddo
      do a=1,size(aux)
         do b=1,size(aux)
            associate(left=>aux(a),right=>aux(b))
               call metric_block(left%basis,right%basis,pos(:,left%atom+1),pos(:,right%atom+1),.true.,metric,stat)
               if (stat/=0) error stop "metric block"
               val=val-.5_dp*dot_product(fit(left%first:left%last),matmul(metric,fit(right%first:right%last)))
            end associate
         enddo
      enddo
   end function
end program

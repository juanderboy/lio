module shell_model
   use iso_fortran_env, only: dp => real64
   use basis_subs, only: contracted_shell, shell_space, normalized_contractions, &
                         cartesian_to_spherical, cartesian_powers
   use one_electron, only: one_electron_block
   use coulomb_fit, only: metric_block, three_center_block
   use linalg_interface, only: dsyev
   implicit none
   type shell
      type(contracted_shell) :: basis
      real(dp) :: center(3)
      integer :: first,last,atom
   end type
contains
   subroutine enumerate(space,z,xyz,list)
      type(shell_space), intent(in) :: space
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: xyz(:,:)
      type(shell), allocatable, intent(out) :: list(:)
      integer :: i,j,k,offset
      k=0
      do i=1,size(z)
         k=k+size(space%elements(z(i))%shells)
      enddo
      allocate(list(k))
      k=0
      do i=1,size(z)
         offset=space%first_sph(i)
         associate (items=>space%elements(z(i))%shells)
            do j=1,size(items)
               k=k+1
               list(k)%basis=items(j)
               list(k)%atom=i-1
               list(k)%center=xyz(:,i)
               list(k)%first=offset
               offset=offset+(2*items(j)%l+1)*size(items(j)%coefficients,2)
               list(k)%last=offset-1
            enddo
         end associate
         if (offset /= space%first_sph(i+1)) error stop "shell offset mismatch"
      enddo
   end subroutine

   subroutine diagonalize(a,e)
      real(dp), intent(inout) :: a(:,:)
      real(dp), intent(out) :: e(:)
      real(dp) :: work(64*size(e))
      integer :: info
      call dsyev('V','L',size(e),a,size(e),e,work,size(work),info)
      if (info/=0) error stop "DSYEV failed"
   end subroutine

   ! A zero-sized B selects direct contraction in the SCF loop.
   subroutine integrals(orb,aux,xyz,z,s,t,v,b,metric)
      type(shell), intent(in) :: orb(:),aux(:)
      real(dp), intent(in) :: xyz(:,:)
      integer, intent(in) :: z(:)
      real(dp), intent(out) :: s(:,:),t(:,:),v(:,:),b(:,:,:),metric(:,:)
      real(dp), allocatable :: pair(:,:,:),three(:,:,:)
      integer :: i,j,k,stat,ii,jj,kk
      call factor_metric(aux,metric)
      do i=1,size(orb)
         do j=1,i
            associate (a=>orb(i),d=>orb(j))
               call one_electron_block(a%basis,d%basis,a%center,d%center,xyz,real(z,dp),size(z),.true.,pair,stat)
               if (stat/=0) error stop "bad one-electron block"
               do ii=a%first,a%last
                  do jj=d%first,d%last
                     associate (p=>pair(ii-a%first+1,jj-d%first+1,:))
                        s(ii,jj)=p(1)
                        t(ii,jj)=p(2)
                        v(ii,jj)=p(3)
                        s(jj,ii)=p(1)
                        t(jj,ii)=p(2)
                        v(jj,ii)=p(3)
                     end associate
                  enddo
               enddo
               if (size(b)==0) cycle
               do k=1,size(aux)
                  associate (q=>aux(k))
                     call three_center_block(a%basis,d%basis,q%basis,a%center,d%center,q%center,.true.,three,stat)
                     if (stat/=0) error stop "bad three-center block"
                     do kk=q%first,q%last
                        b(a%first:a%last,d%first:d%last,kk)=three(:,:,kk-q%first+1)
                        b(d%first:d%last,a%first:a%last,kk)=transpose(three(:,:,kk-q%first+1))
                     enddo
                  end associate
               enddo
            end associate
         enddo
      enddo
   end subroutine

   subroutine factor_metric(aux,metric)
      type(shell), intent(in) :: aux(:)
      real(dp), intent(out) :: metric(:,:)
      real(dp), allocatable :: two(:,:)
      real(dp) :: eig(size(metric,1))
      integer :: i,j,stat
      !$omp parallel do schedule(dynamic) private(j,two,stat)
      do i=1,size(aux)
         do j=1,i
            associate (a=>aux(i),d=>aux(j))
               call metric_block(a%basis,d%basis,a%center,d%center,.true.,two,stat)
               if (stat/=0) error stop "bad metric block"
               metric(a%first:a%last,d%first:d%last)=two
               metric(d%first:d%last,a%first:a%last)=transpose(two)
            end associate
         enddo
      enddo
      !$omp end parallel do
      call diagonalize(metric,eig)
      if (minval(eig)<-1.d-9 .or. maxval(eig)<=1.d-10) error stop "invalid Coulomb metric"
      print *, "Coulomb metric rank",count(eig>1.d-10),size(eig)
      do i=1,size(eig)
         if (eig(i)>1.d-10) then
            metric(:,i)=metric(:,i)/sqrt(eig(i))
         else
            metric(:,i)=0
         endif
      enddo
   end subroutine

   ! Contract one shell triple at a time. The first pass forms (P|rho).
   ! The second uses the global metric solution, never a blockwise inverse.
   subroutine direct_j(orb,aux,density,metric,jmat)
      type(shell), intent(in) :: orb(:),aux(:)
      real(dp), intent(in) :: density(:,:),metric(:,:)
      real(dp), intent(out) :: jmat(:,:)
      real(dp), allocatable :: block(:,:,:),rhs(:),partial(:,:)
      integer :: pass,i,j,k,u,v,w,mu,nu,q,stat
      real(dp) :: value
      allocate(rhs(size(metric,1)),partial(size(metric,1),size(orb)))
      partial=0
      rhs=0
      jmat=0
      do pass=1,2
         ! Each orbital shell owns a column of partial and disjoint rows of J.
         !$omp parallel do schedule(dynamic) private(j,k,u,v,w,mu,nu,q,stat,value,block)
         do i=1,size(orb)
            do j=1,i
               do k=1,size(aux)
                  associate(a=>orb(i),b=>orb(j),c=>aux(k))
                     call three_center_block(a%basis,b%basis,c%basis,a%center,b%center,c%center,.true.,block,stat)
                     if (stat/=0) error stop "bad direct three-center block"
                     do w=1,size(block,3)
                        q=c%first+w-1
                        do v=1,size(block,2)
                           nu=b%first+v-1
                           do u=1,size(block,1)
                              mu=a%first+u-1
                              if (mu<nu) cycle
                              value=block(u,v,w)
                              if (pass==1) then
                                 partial(q,i)=partial(q,i)+value*density(mu,nu)*merge(1,2,mu==nu)
                              else
                                 jmat(mu,nu)=jmat(mu,nu)+value*rhs(q)
                              endif
                           enddo
                        enddo
                     enddo
                  end associate
               enddo
            enddo
         enddo
         !$omp end parallel do
         if (pass==1) then
            rhs=sum(partial,dim=2)
            rhs=matmul(metric,matmul(transpose(metric),rhs))
         endif
      enddo
      do mu=1,size(jmat,1)
         jmat(1:mu-1,mu)=jmat(mu,1:mu-1)
      enddo
   end subroutine

   subroutine shell_bounds(orb,bounds)
      type(shell), intent(in) :: orb(:)
      real(dp), intent(out) :: bounds(:,:)
      real(dp), allocatable :: coef(:,:),tr(:,:)
      integer :: i,stat
      do i=1,size(orb)
         associate(sh=>orb(i)%basis)
            call normalized_contractions(sh,coef,stat)
            if (stat/=0) error stop "invalid screening shell"
            tr=cartesian_to_spherical(sh%l)
            bounds(:,i)=[minval(sh%exponents),maxval(sh%exponents), &
                         maxval(sum(abs(coef),dim=1))*maxval(sum(abs(tr),dim=1))]
         end associate
      enddo
   end subroutine

   ! Monomial derivatives are evaluated without division, including on axes.
   subroutine grid_values(orb,points,ao,mask)
      use iso_c_binding, only: c_signed_char
      integer(c_signed_char), intent(in) :: mask(:,:)
      type(shell), intent(in) :: orb(:)
      real(dp), intent(in) :: points(:,:)
      real(dp), intent(out) :: ao(:,:,0:)
      real(dp), allocatable :: coef(:,:),tr(:,:),pol(:,:),rad(:),dr(:),g(:)
      integer, allocatable :: powers(:,:)
      integer :: i,j,k,d,u,stat,first,ex(3),lower(3)
      real(dp) :: r(3),rr
      do i=1,size(orb)
         associate (sh=>orb(i)%basis)
            call normalized_contractions(sh,coef,stat)
            if (stat/=0) error stop "invalid grid shell"
            powers=cartesian_powers(sh%l)
            tr=cartesian_to_spherical(sh%l)
            allocate(pol(size(tr,1),0:3))
            do j=1,size(points,2)
               if (size(mask,1)>0) then
                  if (mask(i,j)==0) then
                     ao(j,orb(i)%first:orb(i)%last,:)=0.d0
                     cycle
                  endif
               endif
               r=points(:,j)-orb(i)%center
               rr=dot_product(r,r)
               g=exp(-rr*sh%exponents)
               rad=matmul(g,coef)
               dr=matmul(-2*g*sh%exponents,coef)
               do k=1,size(tr,1)
                  ex=powers(:,k)
                  pol(k,0)=product(r**ex)
                  do d=1,3
                     lower=ex
                     lower(d)=max(0,ex(d)-1)
                     pol(k,d)=ex(d)*product(r**lower)
                  enddo
               enddo
               do u=1,size(rad)
                  first=orb(i)%first+(u-1)*size(tr,2)
                  associate (values=>ao(j,first:first+size(tr,2)-1,0:3))
                     values(:,1)=matmul(pol(:,0),tr)
                     do d=1,3
                        values(:,d+1)=rad(u)*matmul(pol(:,d),tr)+dr(u)*r(d)*values(:,1)
                     enddo
                     values(:,1)=rad(u)*values(:,1)
                  end associate
               enddo
            enddo
            deallocate(pol)
         end associate
      enddo
   end subroutine
end module

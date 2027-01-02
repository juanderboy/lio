   subroutine pack_attraction(orb,xyz,charges,nq,offsets,packed,aux,metric)
      use iso_c_binding
      type(shell), intent(in) :: orb(:),aux(:)
      real(dp),intent(out)::metric(:,:)
      type(c_ptr) :: token
      real(dp),intent(in) :: xyz(:,:),charges(:)
      integer,intent(in) :: nq
      integer,allocatable,intent(out) :: offsets(:,:)
      real(dp),allocatable,intent(out) :: packed(:)
      real(dp),allocatable :: pairs(:,:)
      integer :: i,j,l,k,h,n,idx,loc,counts(0:6),starts(0:6),cursor(0:6),width(0:6),status
      real(dp) :: alpha,beta,p,dist,exponent
      integer(8) :: total
      interface
         integer(c_int) function attraction_cuda(ns,nq,xyz,q,counts,pairs,token) bind(c)
            import c_int,c_double,c_ptr
            integer(c_int),value :: ns,nq
            integer(c_int),intent(in):: counts(*)
            real(c_double),intent(in):: xyz(*),q(*),pairs(*)
            type(c_ptr),intent(out)::token
         end function
         integer(c_int) function attraction_finish(token,out) bind(c)
            import c_ptr,c_double,c_int
            type(c_ptr),value::token
            real(c_double),intent(out)::out(*)
         end function
      end interface
      ! Use the same primitive set as the spherical energy and gradient.
      ! A Cartesian rmax cutoff changes both the operator and its derivative.
      total=0
      n=size(orb)
      allocate(offsets(n,n))
      counts=0
      do i=1,n
         do j=1,i
            l=orb(i)%basis%l+orb(j)%basis%l
            if(l<0.or.l>6) error stop "s-f only"
            total=total+int(size(orb(i)%basis%exponents),8)*size(orb(j)%basis%exponents)
            if(total>huge(1)-1) error stop "Too many CUDA primitive pairs"
            counts(l)=counts(l)+size(orb(i)%basis%exponents)*size(orb(j)%basis%exponents)
         enddo
      enddo
      idx=1
      loc=1
      do l=0,6
         width(l)=(l+1)*(l+2)*(l+3)/3
         if(counts(l)>(huge(1)-loc)/width(l)) error stop "CUDA attraction buffer too large"
         starts(l)=loc
         cursor(l)=idx
         idx=idx+counts(l)
         loc=loc+counts(l)*width(l)
      enddo
      allocate(pairs(4,idx-1),packed(loc-1))
      do i=1,n
         do j=1,i
            associate(a=>orb(i),b=>orb(j))
               l=a%basis%l+b%basis%l
               offsets(i,j)=starts(l)
               dist=sum((a%center-b%center)**2)
               do h=1,size(b%basis%exponents)
                  beta=b%basis%exponents(h)
                  do k=1,size(a%basis%exponents)
                     alpha=a%basis%exponents(k)
                     p=alpha+beta
                     exponent=(alpha/p)*beta*dist
                     idx=cursor(l)
                     pairs(1:3,idx)=a%center+(beta/p)*(b%center-a%center)
                     pairs(4,idx)=merge(p,0._dp,exp(-exponent)>0)
                     cursor(l)=idx+1
                     starts(l)=starts(l)+width(l)
                  enddo
               enddo
            end associate
         enddo
      enddo
      status=attraction_cuda(size(charges),nq,xyz,charges,counts,pairs,token)
      if(status/=0) error stop "CUDA attraction launch failed"
      call factor_metric(aux,metric)
      status=attraction_finish(token,packed)
      if(status/=0) error stop "CUDA attraction failed"
      print *, "CUDA attraction primitive pairs",count(pairs(4,:)>0)
   end subroutine

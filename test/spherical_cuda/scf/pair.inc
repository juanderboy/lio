   ! Reserve the gradient buffers before admitting XC tiles. Include inactive
   ! products so the host and device offsets stay independent of density.
   integer(8) function pair_bytes(orb,aux,ns) result(bytes)
      type(shell),intent(in)::orb(:),aux(:)
      integer,intent(in)::ns
      integer :: i,j,l
      integer(8) :: amount
      bytes=56_8*ns
      do i=1,size(aux)
         bytes=bytes+96_8*size(aux(i)%basis%exponents)
      enddo
      do i=1,size(orb)
         do j=1,i
            l=orb(i)%basis%l+orb(j)%basis%l+1
            amount=int(size(orb(i)%basis%exponents),8)*size(orb(j)%basis%exponents)
            bytes=bytes+amount*(44_8+8_8*(l+1)*(l+2)*(l+3))
         enddo
      enddo
   end function

   subroutine plan_pairs(orb,buf)
      type(shell),intent(in)::orb(:)
      type(pair_buffer),intent(out)::buf
      integer :: i,j,n,k,l,amount,width,first(7),offset(7)
      integer(8) :: total
      n=size(orb)
      allocate(buf%start(2,n,n))
      buf%counts=0
      total=0
      do i=1,n
         do j=1,i
            l=orb(i)%basis%l+orb(j)%basis%l+1
            if(l<1.or.l>7) error stop "Expected s-f shells"
            total=total+int(size(orb(i)%basis%exponents),8)*size(orb(j)%basis%exponents)
            if(total>=huge(1)) error stop "Too many gradient pairs"
            amount=size(orb(i)%basis%exponents)*size(orb(j)%basis%exponents)
            buf%counts(l)=buf%counts(l)+amount
         enddo
      enddo
      k=1
      total=1
      do l=1,7
         first(l)=k
         k=k+buf%counts(l)
         offset(l)=int(total)
         total=total+int(buf%counts(l),8)*(l+1)*(l+2)*(l+3)
         if(total>huge(1)) error stop "Gradient buffer too large"
      enddo
      allocate(buf%pairs(4,k-1),buf%atoms(2,k-1),buf%weights(total-1))
      buf%pairs=0
      buf%atoms=0
      buf%weights=0
      do i=1,n
         do j=1,i
            l=orb(i)%basis%l+orb(j)%basis%l+1
            amount=size(orb(i)%basis%exponents)*size(orb(j)%basis%exponents)
            width=(l+1)*(l+2)*(l+3)
            buf%start(:,i,j)=[first(l),offset(l)]
            first(l)=first(l)+amount
            offset(l)=offset(l)+amount*width
         enddo
      enddo
   end subroutine

   subroutine accumulate_sites(buf,xyz,charges,sources,grad)
      use iso_c_binding
      type(pair_buffer),intent(in)::buf
      real(dp),intent(in)::xyz(:,:),charges(:)
      real(dp),intent(inout)::grad(:,:)
      real(dp),allocatable::result(:,:)
      type(fit_source),intent(in)::sources(:)
      integer,allocatable::meta(:,:)
      real(dp),allocatable::coef(:,:)
      integer :: status,i,k,y,z,d,idx
      interface
         integer(c_int) function pair_gradient_cuda(ns,xyz,q,counts,pairs,atoms,dw,nsource,meta,coef,g) bind(c)
            import c_int,c_double
            integer(c_int),value::ns,nsource
            integer(c_int),intent(in)::counts(*),atoms(*),meta(*)
            real(c_double),intent(in)::xyz(*),q(*),pairs(*),dw(*),coef(*)
            real(c_double),intent(out)::g(*)
         end function
      end interface
      allocate(result(3,size(charges)))
      allocate(meta(2,size(sources)),coef(11,size(sources)))
      coef=0
      do i=1,size(sources)
         associate(src=>sources(i))
            meta(:,i)=[src%atom-1,src%l]
            if(src%l>2) cycle
            coef(1,i)=src%gamma
            do k=1,size(src%weight)
               d=sum(src%shift(:,k))
               y=src%shift(2,k)
               z=src%shift(3,k)
               idx=d*(d+1)*(d+2)/6+z*(d+1)-z*(z-1)/2+y
               coef(idx+2,i)=src%weight(k)
            enddo
         end associate
      enddo
      status=pair_gradient_cuda(size(charges),xyz,charges,buf%counts,buf%pairs,buf%atoms,buf%weights, &
                                size(sources),meta,coef,result)
      if(status/=0) error stop "CUDA pair gradients failed"
      grad=grad+result
      print *, "CUDA gradient pairs",count(buf%pairs(4,:)>0),size(buf%weights,kind=8)*8
   end subroutine

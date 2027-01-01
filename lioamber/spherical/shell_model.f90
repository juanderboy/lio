module shell_model
   use iso_fortran_env, only: dp => real64
   use basis_subs, only: contracted_shell, shell_space, normalized_contractions, &
                         cartesian_to_spherical, cartesian_powers
   use one_electron, only: one_electron_block
   use coulomb_fit, only: metric_block, three_center_block
   use linalg_interface, only: dsyev
   use subm_int3lu, only: memo_fit
   implicit none
   type shell
      type(contracted_shell) :: basis
      real(dp) :: center(3)
      integer :: first,last,atom
   end type
   type xc_tile
      integer :: lo,hi
      integer, allocatable :: which(:),ao(:)
   end type
   type memo_cache
      integer, allocatable :: start(:,:,:),idx(:),idx_s(:)
      real(dp), allocatable :: cool(:,:)
      real, allocatable :: cools(:,:)
      real(dp) :: limits(0:2)
   end type
   interface
      subroutine shell_point_order(n,tile,points,idx) bind(c)
         use iso_c_binding, only: c_int,c_double
         integer(c_int), value :: n,tile
         real(c_double), intent(in) :: points(3,*)
         integer(c_int), intent(out) :: idx(*)
      end subroutine
      subroutine shell_grid3(n,z,xyz,nr,rm,e50,w50,e194,w194,cap,points,w,count, &
                             ns,atom,ell,bounds,mask,owner,raw) bind(c)
         use iso_c_binding, only: c_int,c_double,c_signed_char
         integer(c_int), value :: n,cap,ns
         integer(c_int), intent(in) :: atom(*),ell(*)
         real(c_double), intent(in) :: bounds(3,*)
         integer(c_signed_char), intent(out) :: mask(*)
         integer(c_int), optional, intent(out) :: owner(*)
         real(c_double), optional, intent(out) :: raw(*)
         integer(c_int), intent(in) :: z(*),nr(0:*)
         real(c_double), intent(in) :: xyz(3,*),rm(0:*),e50(50,3),w50(50),e194(194,3),w194(194)
         real(c_double), intent(out) :: points(3,*),w(*)
         integer(c_int), intent(out) :: count
      end subroutine
   end interface
contains
   ! Retain entire shells. For r >= 1 the value, gradient and Hessian
   ! are bounded by C*(l+2+2*amax)^2 * r^(l+2) * exp(-amin*r^2).
   ! Use the distance to the tile box only on the decreasing branch.
   subroutine partition_grid(orb,points,weights,owner,raw,tiles)
      type(shell), intent(in) :: orb(:)
      real(dp), intent(inout) :: points(:,:),weights(:),raw(:)
      integer, intent(inout) :: owner(:)
      type(xc_tile), allocatable, intent(out) :: tiles(:)
      integer, parameter :: block_size=1024
      integer, allocatable :: idx(:)
      logical :: keep(size(orb))
      real(dp) :: bounds(3,size(orb)),low(3),high(3),r2,degree,scale,mean
      integer :: n,i,j,k,a,m,b
      n=size(weights)
      allocate(idx(n),tiles((n+block_size-1)/block_size))
      call shell_point_order(n,block_size,points,idx)
      points=points(:,idx)
      weights=weights(idx)
      owner=owner(idx)
      raw=raw(idx)
      call shell_bounds(orb,bounds)
      mean=0
      do b=1,size(tiles)
         associate(t=>tiles(b))
            t%lo=1+(b-1)*block_size
            t%hi=min(n,b*block_size)
            low=minval(points(:,t%lo:t%hi),dim=2)
            high=maxval(points(:,t%lo:t%hi),dim=2)
            m=0
            do i=1,size(orb)
               r2=sum(max(0._dp,low-orb(i)%center,orb(i)%center-high)**2)
               degree=orb(i)%basis%l+2
               keep(i)=.true.
               if (r2>max(1._dp,degree/(2*bounds(1,i)))) then
                  scale=log(bounds(3,i))+2*log(degree+2*bounds(2,i))
                  keep(i)=scale+0.5_dp*degree*log(r2)-bounds(1,i)*r2>log(1.d-14)
               endif
               if (keep(i)) m=m+orb(i)%last-orb(i)%first+1
            enddo
            allocate(t%ao(m),t%which(count(keep)))
            j=0
            k=0
            do i=1,size(orb)
               if (.not.keep(i)) cycle
               j=j+1
               t%which(j)=i
               do a=orb(i)%first,orb(i)%last
                  k=k+1
                  t%ao(k)=a
               enddo
            enddo
            mean=mean+real(m,dp)*(t%hi-t%lo+1)
         end associate
      enddo
      print '(a,i0,a,f10.2)',"Local XC tiles ",size(tiles)," mean active AO ",mean/n
   end subroutine

   subroutine local_shells(orb,t,local)
      type(shell), intent(in) :: orb(:)
      type(xc_tile), intent(in) :: t
      type(shell), allocatable, intent(out) :: local(:)
      integer :: i,k
      local=orb(t%which)
      k=0
      do i=1,size(local)
         associate(s=>local(i))
            s%last=k+s%last-s%first+1
            s%first=k+1
            k=s%last
         end associate
      enddo
   end subroutine

   subroutine native_grid(orb,z,xyz,screen,points,weights,mask,ng,owner,raw)
      use iso_c_binding, only: c_signed_char
      use garcha_mod, only: nr2,rm2,e_,wang,e3,wang3
      use lio_interface, only: gridlio
      integer, allocatable, optional, intent(out) :: owner(:)
      real(dp), allocatable, optional, intent(out) :: raw(:)
      type(shell), intent(in) :: orb(:)
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: xyz(:,:)
      logical, intent(in) :: screen
      real(dp), allocatable, intent(out) :: points(:,:),weights(:)
      integer(c_signed_char), allocatable, intent(out) :: mask(:,:)
      integer, intent(out) :: ng
      real(dp), allocatable :: bounds(:,:)
      integer :: cap,ns,nat
      nat=size(z)
      ns=0
      if (screen) then
         ns=size(orb)
      endif
      allocate(bounds(3,size(orb)))
      bounds=0
      if (ns>0) call shell_bounds(orb,bounds)
      if (any(z<1) .or. any(z>ubound(nr2,1))) error stop "unsupported grid element"
      call gridlio()
      cap=sum(2*nr2(z)*merge(590,194,z==26))
      if (cap<=0 .or. cap>10000000) error stop "invalid grid capacity"
      if (real(ns,dp)*cap>1024.d0**3) error stop "screening mask too large"
      allocate(points(3,cap),weights(cap),mask(ns,cap))
      if (present(owner).neqv.present(raw)) error stop "incomplete grid metadata"
      if (present(owner).and.present(raw)) then
         allocate(owner(cap),raw(cap))
         call shell_grid3(nat,z,xyz,nr2,rm2,e_,wang,e3,wang3,cap,points,weights,ng, &
                          ns,orb%atom,orb%basis%l,bounds,mask,owner,raw)
      else
         call shell_grid3(nat,z,xyz,nr2,rm2,e_,wang,e3,wang3,cap,points,weights,ng, &
                          ns,orb%atom,orb%basis%l,bounds,mask)
      endif
      if (ng<=0) error stop "grid generation failed"
      print *, "LIO level 3 points",ng
   end subroutine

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

   ! Neutral atomic RHF orbitals are stored once per element, in spherical AO order.
   subroutine atomic_seed(path,basis,z,offset,s,occ,huckel,p)
      use ieee_arithmetic, only: ieee_is_finite
      character(*), intent(in) :: path,basis
      integer, intent(in) :: z(:),offset(:),occ(2)
      real(dp), intent(in) :: s(:,:)
      logical, intent(in) :: huckel
      real(dp), intent(out) :: p(:,:,:)
      type atomic_data
         real(dp), allocatable :: e(:),w(:),c(:,:)
      end type
      type(atomic_data) :: atom(36)
      character(8) :: tag
      character(:), allocatable :: raw,stored
      integer :: u,stat,bytes,length,a,n,m,i,j,k,b,l,r
      real(dp), allocatable :: c(:,:),e(:),ov(:,:),x(:,:),f(:,:),ev(:),mo(:,:)
      inquire(file=basis,size=bytes)
      if (bytes<1.or.bytes>64*1024**2) error stop "invalid atomic guess basis"
      allocate(character(bytes) :: raw,stored)
      open(newunit=u,file=basis,access="stream",form="unformatted",status="old",action="read")
      read(u) raw
      close(u)
      open(newunit=u,file=path,access="stream",form="unformatted",status="old",action="read",iostat=stat)
      if (stat/=0) error stop "cannot open atom_file"
      read(u,iostat=stat) tag,length
      if (stat/=0) error stop "missing atom_file header"
      if (tag/="LIOATOM1".or.length/=bytes) error stop "incompatible atomic guess header"
      read(u,iostat=stat) stored
      if (stat/=0) error stop "truncated atomic basis"
      if (stored/=raw) error stop "atom_file basis mismatch"
      do
         read(u,iostat=stat) a,n,m
         if (stat/=0) error stop "truncated atomic table"
         if (a==0.and.n==0.and.m==0) exit
         if (a<1.or.a>size(atom).or.n<1.or.n>512.or.m<1.or.m>n) error stop "invalid atomic dimensions"
         associate(t=>atom(a))
            if (allocated(t%e)) error stop "duplicate atomic record"
            allocate(t%e(m),t%w(m),t%c(n,m))
            read(u,iostat=stat) t%e,t%w,t%c
            if (stat/=0) error stop "truncated atomic orbitals"
            if (.not.all(ieee_is_finite(t%e)).or..not.all(ieee_is_finite(t%w)).or. &
                .not.all(ieee_is_finite(t%c))) error stop "nonfinite atomic orbitals"
            if (any(t%w<=0).or.any(t%w>2.00000001_dp).or.abs(sum(t%w)-a)>1.d-7) error stop "invalid occupations"
         end associate
      enddo
      close(u)
      m=0
      do i=1,size(z)
         a=z(i)
         if (a<1.or.a>size(atom)) error stop "unsupported atom"
         if (.not.allocated(atom(a)%e)) error stop "missing atomic orbitals"
         if (offset(i+1)-offset(i)/=size(atom(a)%c,1)) error stop "atomic AO count mismatch"
         m=m+size(atom(a)%e)
      enddo
      p=0
      if (huckel) allocate(c(size(s,1),m),e(m),source=0._dp)
      b=0
      do i=1,size(z)
         l=offset(i)
         r=offset(i+1)-1
         associate(t=>atom(z(i)))
            k=size(t%e)
            if (huckel) then
               c(l:r,b+1:b+k)=t%c
               e(b+1:b+k)=t%e
               b=b+k
            else
               p(l:r,l:r,1)=matmul(t%c*spread(t%w/2,1,r-l+1),transpose(t%c))
            endif
         end associate
      enddo
      if (.not.huckel) then
         p(:,:,2)=p(:,:,1)
         return
      endif
      ! Extended Huckel in the nonorthogonal occupied atomic subspace.
      if (maxval(occ)>m) error stop "atomic Huckel space too small for occupations"
      ov=matmul(transpose(c),matmul(s,c))
      allocate(f(m,m),ev(m))
      do j=1,m
         do i=1,m
            f(i,j)=0.875_dp*(e(i)+e(j))*ov(i,j)
         enddo
         f(j,j)=e(j)
      enddo
      call diagonalize(ov,ev)
      if (minval(ev)<1.d-9) error stop "dependent atomic Huckel orbitals"
      x=ov/spread(sqrt(ev),1,m)
      f=matmul(transpose(x),matmul(f,x))
      call diagonalize(f,ev)
      mo=matmul(c,matmul(x,f(:,:maxval(occ))))
      do k=1,2
         p(:,:,k)=matmul(mo(:,:occ(k)),transpose(mo(:,:occ(k))))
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
   subroutine integrals(orb,aux,xyz,z,s,t,v,b,metric,sites)
      real(dp), optional, intent(in) :: sites(:)
      real(dp), allocatable :: charges(:)
      type(shell), intent(in) :: orb(:),aux(:)
      real(dp), intent(in) :: xyz(:,:)
      integer, intent(in) :: z(:)
      real(dp), intent(out) :: s(:,:),t(:,:),v(:,:),b(:,:,:),metric(:,:)
      real(dp), allocatable :: pair(:,:,:),three(:,:,:)
      integer :: i,j,k,stat,ii,jj,kk
      if (present(sites)) then
         allocate(charges,source=sites)
      else
         allocate(charges,source=real(z,dp))
      endif
      call factor_metric(aux,metric)
      !$omp parallel do schedule(dynamic) private(j,k,stat,ii,jj,kk,pair,three)
      do i=1,size(orb)
         do j=1,i
            associate (a=>orb(i),d=>orb(j))
               call one_electron_block(a%basis,d%basis,a%center,d%center,xyz,charges,size(z),.true.,pair,stat)
               if (stat/=0) error stop "bad one-electron block"
               do ii=a%first,a%last
                  do jj=d%first,d%last
                     associate (p=>pair(ii-a%first+1,jj-d%first+1,:))
                        s(ii,jj)=p(1)
                        t(ii,jj)=p(2)
                        v(ii,jj)=p(3)+p(4)
                        s(jj,ii)=p(1)
                        t(jj,ii)=p(2)
                        v(jj,ii)=p(3)+p(4)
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
      !$omp end parallel do
   end subroutine

   ! Like int3mem, classify primitive products *before* contraction.
   ! One contracted AO pair may contribute to both precision tables.
   subroutine plan_memo(orb,m,mixed,cache,bytes)
      use basis_data, only: rmax,rmaxs
      type(shell), intent(in) :: orb(:)
      integer, intent(in) :: m
      logical, intent(in) :: mixed
      type(memo_cache), intent(out) :: cache
      integer(8), intent(out) :: bytes
      integer :: i,j,u,v,t,np,counts(2)
      real(dp) :: x,y,r2,rexp
      logical :: active(2)
      cache%limits=[0._dp,huge(1._dp),huge(1._dp)]
      if (mixed) cache%limits=[0._dp,real(rmaxs,dp),real(rmax,dp)]
      allocate(cache%start(2,size(orb),size(orb)),source=0)
      counts=0
      do i=1,size(orb)
         do j=1,i
            associate(a=>orb(i),d=>orb(j))
               r2=sum((a%center-d%center)**2)
               active=.false.
               do u=1,size(a%basis%exponents)
                  x=a%basis%exponents(u)
                  do v=1,size(d%basis%exponents)
                     y=d%basis%exponents(v)
                     rexp=x*y*r2/(x+y)
                     if (rexp<cache%limits(2)) active(merge(1,2,rexp<cache%limits(1)))=.true.
                  enddo
               enddo
               np=(a%last-a%first+1)*(d%last-d%first+1)
               if (i==j) np=(a%last-a%first+1)*(a%last-a%first+2)/2
               do t=1,2
                  if (.not.active(t)) cycle
                  cache%start(t,i,j)=counts(t)+1
                  counts(t)=counts(t)+np
               enddo
            end associate
         enddo
      enddo
      bytes=(8_8*counts(1)+4_8*counts(2))*m
      print *, "MEMO double and single pairs",counts
      allocate(cache%idx(counts(1)),cache%idx_s(counts(2)))
   end subroutine

   subroutine build_packed(orb,aux,cache)
      use coulomb_fit, only: fit_shell,prepare_fit_shell,contract_fit
      type(fit_shell), allocatable :: ao(:),fit(:)
      type(shell), intent(in) :: orb(:),aux(:)
      type(memo_cache), intent(inout) :: cache
      real(dp), allocatable :: block(:,:,:)
      integer :: i,j,k,mu,nu,stat,n,m,t,col,ind
      n=orb(size(orb))%last
      m=aux(size(aux))%last
      allocate(ao(size(orb)),fit(size(aux)))
      do i=1,size(orb)
         call prepare_fit_shell(orb(i)%basis,.true.,ao(i),stat)
         if (stat/=0) error stop "invalid MEMO orbital shell"
      enddo
      do i=1,size(aux)
         call prepare_fit_shell(aux(i)%basis,.true.,fit(i),stat)
         if (stat/=0) error stop "invalid MEMO fitting shell"
      enddo
      allocate(cache%cool(m,size(cache%idx)),cache%cools(m,size(cache%idx_s)))
      !$omp parallel do schedule(dynamic) private(j,k,mu,nu,stat,block,t,col,ind)
      do i=1,size(orb)
         do j=1,i
            do t=1,2
               if (cache%start(t,i,j)==0) cycle
               do k=1,size(aux)
                  associate(a=>orb(i),d=>orb(j),q=>aux(k))
                     call contract_fit(ao(i),ao(j),fit(k),a%center,d%center,q%center, &
                                             block,stat,cache%limits(t-1:t))
                     if (stat/=0) error stop "bad MEMO three-center block"
                     col=cache%start(t,i,j)
                     do mu=a%first,a%last
                        do nu=d%first,min(mu,d%last)
                           ind=mu+(2*n-nu)*(nu-1)/2
                           associate(vec=>block(mu-a%first+1,nu-d%first+1,:))
                              if (t==1) then
                                 if (k==1) cache%idx(col)=ind
                                 cache%cool(q%first:q%last,col)=vec
                              else
                                 if (k==1) cache%idx_s(col)=ind
                                 cache%cools(q%first:q%last,col)=real(vec)
                              endif
                           end associate
                           col=col+1
                        enddo
                     enddo
                  end associate
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
   end subroutine

   ! Project spherical atomic screening charges into the existing Coulomb
   ! fitting basis. Only the initial operator receives the added potential.
   subroutine sap_screening(path,z,xyz,aux,metric,cache,hvec)
      use ieee_arithmetic, only: ieee_is_finite
      character(*), intent(in) :: path
      integer, intent(in) :: z(:)
      type(shell), intent(in) :: aux(:)
      type(memo_cache), intent(in) :: cache
      real(dp), intent(in) :: xyz(:,:),metric(:,:)
      real(dp), intent(inout) :: hvec(:)
      type(contracted_shell) :: atom(54)
      real(dp) :: scale(54),pi
      real(dp), allocatable :: w(:,:),two(:,:),rhs(:),fit(:),terms(:)
      integer :: unit,stat,i,k,n,a,j
      pi=acos(-1._dp)
      block
         character(4096) :: home
         if (len_trim(path)==0) then
            call get_environment_variable("LIOHOME",home,status=stat)
            if (stat/=0.or.len_trim(home)==0) error stop "set LIOHOME or supply sap_file for SAP"
            open(newunit=unit,file=trim(home)//"/dat/basis/sap_grasp_large.dat", &
                 status="old",action="read",iostat=stat)
            if (stat/=0) error stop "cannot open bundled SAP table under LIOHOME/dat/basis"
         else
            open(newunit=unit,file=path,status="old",action="read",iostat=stat)
            if (stat/=0) error stop "cannot open SAP file"
         endif
      end block
      do
         read(unit,*,iostat=stat) a,n
         if (stat/=0) error stop "invalid SAP header or missing terminator"
         if (a==0.and.n==0) exit
         if (a<1.or.a>size(atom).or.n<1.or.n>256) error stop "invalid SAP element or size"
         if (allocated(atom(a)%exponents)) error stop "duplicate SAP element"
         associate(q=>atom(a))
            q%l=0
            allocate(q%exponents(n),q%coefficients(n,1))
            do j=1,n
               read(unit,*,iostat=stat) q%exponents(j),q%coefficients(j,1)
               if (stat/=0) error stop "invalid SAP row"
            enddo
            if (.not.all(ieee_is_finite(q%exponents)).or.any(q%exponents<=0).or. &
                .not.all(ieee_is_finite(q%coefficients))) error stop "invalid SAP primitive"
            if (abs(sum(q%coefficients)-a)>1.d-6) error stop "invalid SAP atomic charge"
            ! Input Gaussians have unit integral. metric_block normalizes
            ! the contraction in L2, so recover its charge after normalization.
            q%coefficients(:,1)=q%coefficients(:,1)*(q%exponents/(2*pi))**0.75_dp
            call normalized_contractions(q,w,stat)
            if (stat/=0) error stop "invalid SAP contraction"
            scale(a)=a/sum(w(:,1)*(pi/q%exponents)**1.5_dp)
            if (.not.ieee_is_finite(scale(a)).or.scale(a)<=0) error stop "invalid SAP normalization"
         end associate
      enddo
      close(unit)
      if (any(z<1).or.any(z>size(atom))) error stop "unsupported SAP atomic number"
      do i=1,size(z)
         if (.not.allocated(atom(z(i))%exponents)) error stop "missing SAP element"
      enddo
      allocate(rhs(size(metric,1)),source=0._dp)
      !$omp parallel do schedule(dynamic) private(i,a,two,stat)
      do k=1,size(aux)
         associate(q=>aux(k))
            do i=1,size(z)
               a=z(i)
               call metric_block(q%basis,atom(a),q%center,xyz(:,i),.true.,two,stat)
               if (stat/=0) error stop "SAP projection failed"
               rhs(q%first:q%last)=rhs(q%first:q%last)+scale(a)*two(:,1)
            enddo
         end associate
      enddo
      !$omp end parallel do
      fit=matmul(metric,matmul(transpose(metric),rhs))
      if (size(cache%idx)>0) then
         terms=matmul(fit,cache%cool)
         hvec(cache%idx)=hvec(cache%idx)+terms
      endif
      if (size(cache%idx_s)>0) then
         terms=real(matmul(real(fit),cache%cools),dp)
         hvec(cache%idx_s)=hvec(cache%idx_s)+terms
      endif
      if (.not.all(ieee_is_finite(hvec))) error stop "nonfinite SAP guess"
   end subroutine

   subroutine packed_j(cache,density,metric,jmat,energy,fit)
      real(dp), optional, intent(out) :: fit(:)
      real(dp), optional, intent(out) :: energy
      type(memo_cache), intent(in) :: cache
      real(dp), intent(in) :: density(:,:),metric(:,:)
      real(dp), intent(out) :: jmat(:,:)
      real(dp), allocatable :: rho(:),fock(:),h(:),af(:)
      real(dp) :: ea,eb,unused(1)
      integer :: m,n,np,nu,k
      n=size(density,1)
      m=size(metric,1)
      np=n*(n+1)/2
      allocate(rho(np),fock(np),h(np),af(m))
      h=0
      k=1
      do nu=1,n
         rho(k)=density(nu,nu)
         rho(k+1:k+n-nu)=2*density(nu+1:n,nu)
         k=k+n-nu+1
      enddo
      ! Total density gives the same J for both spins. Zero H isolates J.
      call memo_fit(np,m,size(cache%idx),size(cache%idx_s),cache%cool,cache%cools, &
                    cache%idx,cache%idx_s,af,rho,unused,fock,h,.false.,.true.,ea,eb,projector=metric)
      if (present(fit)) fit=af
      if (present(energy)) energy=ea-0.5_dp*eb
      k=1
      do nu=1,n
         jmat(nu:n,nu)=fock(k:k+n-nu)
         jmat(nu,nu+1:n)=jmat(nu+1:n,nu)
         k=k+n-nu+1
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
   subroutine grid_values(orb,points,ao,mask,hess)
      use omp_lib, only: omp_in_parallel
      use iso_c_binding, only: c_signed_char
      real(dp), optional, intent(out) :: hess(:,:,:,:)
      integer(c_signed_char), intent(in) :: mask(:,:)
      type(shell), intent(in) :: orb(:)
      real(dp), intent(in) :: points(:,:)
      real(dp), intent(out) :: ao(:,:,0:)
      real(dp), allocatable :: coef(:,:),tr(:,:),pol(:,:),rad(:),dr(:),g(:)
      integer, allocatable :: powers(:,:)
      integer :: i,j,k,d,u,stat,first,ex(3),lower(3)
      real(dp) :: r(3),rr
      real(dp), allocatable :: ddr(:),second(:)
      integer :: a,b,mult
      ! Each shell owns disjoint AO columns, including optional Hessians.
      !$omp parallel do default(none) shared(orb,points,ao,mask,hess) schedule(dynamic) &
      !$omp& private(coef,tr,pol,rad,dr,g,powers,j,k,d,u,stat,first,ex,lower,r,rr,ddr,second,a,b,mult) &
      !$omp& if(.not.omp_in_parallel().and.size(points,2,kind=8)*size(orb)>50000)
      do i=1,size(orb)
         associate (sh=>orb(i)%basis)
            call normalized_contractions(sh,coef,stat)
            if (stat/=0) error stop "invalid grid shell"
            powers=cartesian_powers(sh%l)
            tr=cartesian_to_spherical(sh%l)
            allocate(pol(size(tr,1),0:3))
            allocate(second(size(tr,1)))
            do j=1,size(points,2)
               if (size(mask,1)>0) then
                  if (mask(i,j)==0) then
                     ao(j,orb(i)%first:orb(i)%last,:)=0.d0
                     if (present(hess)) hess(j,orb(i)%first:orb(i)%last,:,:)=0
                     cycle
                  endif
               endif
               r=points(:,j)-orb(i)%center
               rr=dot_product(r,r)
               g=exp(-rr*sh%exponents)
               rad=matmul(g,coef)
               dr=matmul(-2*g*sh%exponents,coef)
               if (present(hess)) ddr=matmul(4*g*sh%exponents**2,coef)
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
                     if (present(hess)) then
                        do a=1,3
                           do b=1,a
                              do k=1,size(tr,1)
                                 lower=powers(:,k)
                                 mult=lower(a)
                                 lower(a)=max(0,lower(a)-1)
                                 mult=mult*lower(b)
                                 lower(b)=max(0,lower(b)-1)
                                 second(k)=mult*product(r**lower)
                              enddo
                              associate (h=>hess(j,first:first+size(tr,2)-1,a,b))
                                 h=matmul(rad(u)*second+dr(u)*(r(a)*pol(:,b)+r(b)*pol(:,a)),tr) &
                                   +(ddr(u)*r(a)*r(b)+merge(dr(u),0._dp,a==b))*values(:,1)
                                 hess(j,first:first+size(tr,2)-1,b,a)=h
                              end associate
                           enddo
                        enddo
                     endif
                     values(:,1)=rad(u)*values(:,1)
                  end associate
               enddo
            enddo
            deallocate(second)
            deallocate(pol)
         end associate
      enddo
      !$omp end parallel do
   end subroutine
end module

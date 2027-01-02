! Export the CPU shell convention and a dense, unscreened level-3 water grid.
program reference
   use shell_model, only: dp,shell,enumerate,native_grid,grid_values,partition_grid,xc_tile,plan_memo,memo_cache
   use shell_model, only: local_shells
   use shell_solver, only: xc
   use basis_subs, only: molecular_shells,inspect_basis,normalized_contractions,cartesian_powers,cartesian_to_spherical
   use iso_c_binding, only: c_signed_char
   use omp_lib, only: omp_get_wtime
   implicit none
   type(molecular_shells) :: model
   type(memo_cache) :: memo
   integer(8) :: ri_bytes
   type(xc_tile), allocatable :: tiles(:)
   integer, allocatable :: owner(:)
   real(dp), allocatable :: raw(:)
   character(12) :: mode
   type(shell), allocatable :: orb(:)
   integer(c_signed_char), allocatable :: mask(:,:)
   real(dp), allocatable :: grid(:,:),weights(:),pts(:,:),ao(:,:,:),h(:,:,:,:),coef(:,:),tr(:,:)
   integer, allocatable :: powers(:,:)
   real(dp), allocatable :: xyz(:,:)
   real(dp) :: t
   integer, allocatable :: z(:)
   integer :: nat,i,j,k,u,n,ng,na,stat,f,l,rep
   call get_command_argument(1,mode)
   nat=3
   if (mode=="density".or.mode=="dzvp") read(*,*) nat
   if (nat<1.or.nat>1000) error stop "invalid atom count"
   allocate(z(nat),xyz(3,nat))
   do i=1,nat
      read(*,*) z(i),xyz(:,i)
   enddo
   xyz=xyz/0.529177210903_dp
   if (mode=="dzvp") then
      call inspect_basis("DZVP","DZVP Coulomb Fitting",.true.,z,model,stat)
   else
      call inspect_basis("basis","",.false.,z,model,stat)
   endif
   if (stat/=0) error stop "basis"
   call enumerate(model%orbital,z,xyz,orb)
   call native_grid(orb,z,xyz,.false.,grid,weights,mask,ng,owner,raw)
   na=model%orbital%nsph
   if(mode=="tiles".or.mode=="density".or.mode=="dzvp") then
      n=ng
      call partition_grid(orb,grid(:,:n),weights(:n),owner(:n),raw(:n),tiles)
      open(newunit=f,file="grid.bin",access="stream",form="unformatted",status="replace")
      call plan_memo(orb,model%auxiliary%nsph,.true.,memo,ri_bytes)
      write(f) size(tiles),model%auxiliary%nsph,ri_bytes,weights(:n),owner(:n),raw(:n)
      do i=1,size(tiles)
         associate(b=>tiles(i))
            write(f) b%lo-1,b%hi-b%lo+1,size(b%ao),b%ao-1
         end associate
      enddo
      close(f)
      pts=grid(:,:n)
   else
      ! Add exact centers, near-center displacements, axes and an irregular tail.
      n=ng+31
      allocate(pts(3,n))
      pts(:,:ng)=grid(:,:ng)
      k=ng
      do i=1,3
         k=k+1
         pts(:,k)=xyz(:,i)
         do j=1,3
            do u=1,3
               k=k+1
               pts(:,k)=xyz(:,i)
               pts(j,k)=pts(j,k)+merge(1.d-10,real(2*u-5,dp)*0.35_dp,u==1)
            enddo
         enddo
      enddo
      pts(:,n)=[0.17_dp,-0.31_dp,1.23_dp]
   endif
   open(newunit=f,file="input.bin",access="stream",form="unformatted",status="replace")
   write(f) n,na,size(orb),pts
   do i=1,size(orb)
      associate (s=>orb(i))
         l=s%basis%l
         call normalized_contractions(s%basis,coef,stat)
         if (stat/=0.or.l>3) error stop "expected normalized s-f shell"
         tr=cartesian_to_spherical(l)
         powers=cartesian_powers(l)
         write(f) l,s%first-1,size(coef,1),size(coef,2),s%center,s%basis%exponents,coef,powers,tr
      end associate
   enddo
   close(f)
   print *, "points, AOs, shells",n,na,size(orb)
   if(mode=="density".or.mode=="dzvp") then
      call fixed_density()
      stop
   endif
   allocate(ao(n,na,0:3),h(n,na,3,3))
   do rep=0,3
      t=omp_get_wtime()
      call grid_values(orb,pts,ao,mask,h)
      print *, "CPU ms",1000*(omp_get_wtime()-t)
   enddo
   open(newunit=f,file="cpu.bin",access="stream",form="unformatted",status="replace")
   write(f) ao,h(:,:,1,1),h(:,:,1,2),h(:,:,1,3),h(:,:,2,2),h(:,:,2,3),h(:,:,3,3)
   close(f)
contains
   subroutine fixed_density()
      type(shell), allocatable :: subset(:)
      integer(c_signed_char) :: empty(0,0)
      real(dp), allocatable :: p(:,:,:),rho(:,:,:),partials(:,:,:),energy(:),values(:,:,:),local_p(:,:,:)
      real(dp), allocatable :: projection(:,:,:),vxc(:,:,:),dv(:,:,:)
      integer :: b,m,np,unit,proj
      real(dp) :: part,total,start,elapsed
      allocate(p(na,na,2),vxc(na,na,2))
      vxc=0
      open(newunit=unit,file="density.bin",access="stream",form="unformatted",status="old")
      read(unit) p
      close(unit)
      open(newunit=unit,file="xc.bin",access="stream",form="unformatted",status="replace")
      open(newunit=proj,file="projected.bin",access="stream",form="unformatted",status="replace")
      total=0
      elapsed=0
      do b=1,size(tiles)
         associate(tile=>tiles(b))
            np=tile%hi-tile%lo+1
            m=size(tile%ao)
            if (m==0) then
               write(unit) (0._dp,j=1,17*np)
               cycle
            endif
            call local_shells(orb,tile,subset)
            allocate(values(np,m,0:3),rho(4,np,2),partials(4,np,2),energy(np))
            call grid_values(subset,pts(:,tile%lo:tile%hi),values,empty)
            local_p=p(tile%ao,tile%ao,:)
            allocate(projection(np,m,2),dv(m,m,2))
            start=omp_get_wtime()
            call xc(values,weights(tile%lo:tile%hi),local_p,rho,part,dv, &
                    partials=partials,local=energy,projected=projection)
            do j=1,m
               do i=1,m
                  vxc(tile%ao(i),tile%ao(j),:)=vxc(tile%ao(i),tile%ao(j),:)+dv(i,j,:)
               enddo
            enddo
            elapsed=elapsed+omp_get_wtime()-start
            total=total+part
            write(unit) rho,partials,energy
            write(proj) projection([1,1+np/2,np],:,:)
            deallocate(values,rho,partials,energy,projection,dv)
         end associate
      enddo
      close(unit)
      close(proj)
      open(newunit=unit,file="vxc.bin",access="stream",form="unformatted",status="replace")
      write(unit) vxc
      close(unit)
      print *, "CPU XC energy and seconds",total,elapsed
   end subroutine
end program

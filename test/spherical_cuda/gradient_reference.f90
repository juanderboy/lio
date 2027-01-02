! Explicit XC derivative only. The input spin matrices stay fixed in AO order.
program gradient_reference
   use shell_model, only: dp,shell,enumerate,native_grid,partition_grid,xc_tile,local_shells
   use shell_gradient, only: becke_pair,becke_geometry,xc_gradient
   use basis_subs, only: molecular_shells,inspect_basis
   use garcha_mod, only: rm2
   use iso_c_binding, only: c_signed_char
   use omp_lib, only: omp_get_wtime
   implicit none
   type(molecular_shells) :: model
   type(shell), allocatable :: orb(:),subset(:)
   type(xc_tile), allocatable :: tiles(:)
   type(becke_pair), allocatable :: pairs(:,:)
   integer(c_signed_char), allocatable :: mask(:,:)
   real(dp), allocatable :: xyz(:,:),grid(:,:),weights(:),raw(:),p(:,:,:),local_p(:,:,:)
   real(dp), allocatable :: grad(:,:),part(:,:),tile_grad(:,:),tile_part(:,:)
   integer, allocatable :: z(:),owner(:),atom(:)
   integer :: nat,i,j,b,k,stat,ng,na,f
   real(dp) :: start
   character(12) :: mode
   call get_command_argument(1,mode)
   read(*,*) nat
   if(nat<1.or.nat>1000) error stop "atom count"
   allocate(z(nat),xyz(3,nat),grad(3,nat),part(3,nat))
   do i=1,nat
      read(*,*) z(i),xyz(:,i)
   enddo
   xyz=xyz/0.529177210903_dp
   if(mode=="dzvp") then
      call inspect_basis("DZVP","DZVP Coulomb Fitting",.true.,z,model,stat)
   else
      call inspect_basis("basis","",.false.,z,model,stat)
   endif
   if(stat/=0) error stop "basis"
   call enumerate(model%orbital,z,xyz,orb)
   call native_grid(orb,z,xyz,.false.,grid,weights,mask,ng,owner,raw)
   call partition_grid(orb,grid(:,:ng),weights(:ng),owner(:ng),raw(:ng),tiles)
   na=model%orbital%nsph
   allocate(p(na,na,2),atom(na))
   do i=1,size(orb)
      atom(orb(i)%first:orb(i)%last)=orb(i)%atom
   enddo
   open(newunit=f,file="sites.bin",access="stream",form="unformatted",status="replace")
   write(f) nat,xyz,rm2(z),atom
   close(f)
   open(newunit=f,file="density.bin",access="stream",form="unformatted",status="old")
   read(f) p
   close(f)
   grad=0
   part=0
   start=omp_get_wtime()
   call becke_geometry(xyz,z,pairs)
   !$omp parallel do schedule(dynamic,1) ordered private(subset,local_p,i,j,tile_grad,tile_part)
   do k=1,size(tiles)
      associate(t=>tiles(k))
         if (size(t%ao)==0) cycle
         allocate(tile_grad(3,nat),tile_part(3,nat))
         tile_grad=0
         tile_part=0
         call local_shells(orb,t,subset)
         local_p=p(t%ao,t%ao,:)
         do i=t%lo,t%hi,512
            j=min(i+511,t%hi)
            call xc_gradient(subset,xyz,pairs,local_p,grid(:,i:j),weights(i:j),owner(i:j),raw(i:j),tile_grad,tile_part)
         enddo
         !$omp ordered
         grad=grad+tile_grad
         part=part+tile_part
         !$omp end ordered
         deallocate(tile_grad,tile_part)
      end associate
   enddo
   !$omp end parallel do
   print *, "CPU XC gradient seconds",omp_get_wtime()-start
   open(newunit=f,file="gradient.bin",access="stream",form="unformatted",status="replace")
   write(f) grad-part,part
   close(f)
end program

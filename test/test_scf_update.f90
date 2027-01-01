! Regression for the shared Cartesian/spherical SCF update, CPU double.
program test_scf_update
   use converger_subs, only: converger_init, converger_finalise, converger_setup, &
                             scf_update_spin, scf_accept_density
   use converger_data, only: rho_diff
   use typedef_operator, only: operator
   use typedef_cumat, only: cumat_r
   implicit none
   integer, parameter :: n=128
   type(operator) :: fock,dens
   type(cumat_r) :: x,y
   real(8) :: unit(n,n),h(n,n),p(n,n),coef(n,n),ao(n,n),eig(n)
   real(8) :: previous(3),current(2,2)
   integer :: i,streak
   logical :: pseudo,converged,switched

   unit=0
   h=0
   do i=1,n
      unit(i,i)=1
      h(i,i)=i
   enddo
   p=0
   p(1,1)=2
   call x%init(n,unit)
   call y%init(n,unit)
   call converger_init(n,.false.)
   call dens%Sets_data_AO(p)
   call fock%Sets_data_AO(h)
   call converger_setup(1,n,dens,fock,-1.d0,x,y)
   streak=0
   ao=-1
   call scf_update_spin(1,1,1,2.d0,1.d0,x,fock,dens,coef,ao,eig,.false.,.false.,streak,pseudo)
   if (pseudo.or.any(ao(:,2:)/=-1.d0)) error stop "unexpected virtual transform"
   if (maxval(abs(dens%data_AO-p))>1.d-12) error stop "closed-shell occupation"

   ! Test the existing safe-gap path and periodic canonical refresh.
   call scf_update_spin(1,1,1,2.d0,1.d0,x,fock,dens,coef,ao,eig,.false.,.true.,streak,pseudo)
   if (.not.pseudo.or.streak/=1) error stop "pseudo path not taken"
   streak=8
   call scf_update_spin(1,1,1,2.d0,1.d0,x,fock,dens,coef,ao,eig,.false.,.true.,streak,pseudo)
   if (pseudo.or.streak/=0) error stop "missing canonical refresh"
   call scf_update_spin(1,1,0,1.d0,1.d0,x,fock,dens,coef,ao,eig,.true.,.false.,streak,pseudo)
   if (maxval(abs(ao-coef))>1.d-12.or.any(dens%data_AO/=0.d0)) error stop "empty spin channel"

   ! Only the lower triangle participates. The check must precede packing.
   switched=.false.
   previous=0
   current=reshape([1.d0,0.25d0,-9.d0,2.d0],[2,2])
   call scf_accept_density(previous,current,0.d0,0.d0,1,converged,.false.,switched)
   if (converged.or.rho_diff<=0) error stop "old density overwritten too early"
   if (any(previous/=[1.d0,0.25d0,2.d0])) error stop "wrong packing"
   call scf_accept_density(previous,current,0.d0,0.d0,2,converged,.false.,switched)
   if (.not.converged.or.rho_diff/=0.d0) error stop "stationary density rejected"
   call converger_finalise()
   call x%destroy()
   call y%destroy()
end program

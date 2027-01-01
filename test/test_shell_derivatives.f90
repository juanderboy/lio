! Independent central differences on primitive-center derivatives before SCF.
program test_shell_derivatives
   use basis_subs, only: contracted_shell
   use one_electron, only: one_electron_block
   use coulomb_fit, only: metric_block,three_center_block
   implicit none
   type(contracted_shell) :: a,b,c
   real(8), parameter :: step=1.d-5
   real(8) :: x(3),y(3),z(3),dx(3),sites(3,2),charge(2),err(3)
   real(8), allocatable :: plus(:,:,:),minus(:,:,:),deriv(:,:,:),gp(:,:),gm(:,:),dg(:,:)
   integer :: l,d,stat
   x=[0.2d0,-0.3d0,0.4d0]
   y=[1.1d0,0.7d0,-0.8d0]
   z=[-0.6d0,0.9d0,0.3d0]
   sites(:,1)=x
   sites(:,2)=z
   charge=[8.d0,-0.3d0]
   a%exponents=[1.7d0,0.4d0]
   a%coefficients=reshape([0.8d0,-0.2d0,0.4d0,0.9d0],[2,2])
   b%l=1
   b%exponents=[0.7d0]
   b%coefficients=reshape([1.d0],[1,1])
   c=b
   c%l=2
   err=0
   do l=0,4
      a%l=l
      do d=1,3
         dx=0
         dx(d)=step
         call one_electron_block(a,b,x+dx,y,sites,charge,1,.true.,plus,stat)
         if (stat/=0) error stop "one-electron plus"
         call one_electron_block(a,b,x-dx,y,sites,charge,1,.true.,minus,stat)
         if (stat/=0) error stop "one-electron minus"
         call one_electron_block(a,b,x,y,sites,charge,1,.true.,deriv,stat,d)
         if (stat/=0) error stop "one-electron derivative"
         err(1)=max(err(1),maxval(abs((plus-minus)/(2*step)-deriv)))
         call metric_block(a,c,x+dx,z,.true.,gp,stat)
         if (stat/=0) error stop "metric plus"
         call metric_block(a,c,x-dx,z,.true.,gm,stat)
         if (stat/=0) error stop "metric minus"
         call metric_block(a,c,x,z,.true.,dg,stat,d)
         if (stat/=0) error stop "metric derivative"
         err(2)=max(err(2),maxval(abs((gp-gm)/(2*step)-dg)))
         call three_center_block(a,b,c,x+dx,y,z,.true.,plus,stat)
         if (stat/=0) error stop "three-center plus"
         call three_center_block(a,b,c,x-dx,y,z,.true.,minus,stat)
         if (stat/=0) error stop "three-center minus"
         call three_center_block(a,b,c,x,y,z,.true.,deriv,stat,axis=d)
         if (stat/=0) error stop "three-center derivative"
         err(3)=max(err(3),maxval(abs((plus-minus)/(2*step)-deriv)))
      enddo
   enddo
   print *, "Maximum errors (one-electron, metric, three-center)",err
   if (.not.all(err<1.d-7)) error stop "shell derivative mismatch"
end program

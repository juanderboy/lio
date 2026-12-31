! Exercise mode 7 with its default threshold against a built LIO library.
program test_ad_cdiis
   use lionml_data, only: lio
   use converger_data, only: ad_cdiis_delta, energy_list, BMAT
   use converger_subs, only: converger_options_check, ediis_init
   use converger_data, only: ndiis, conver_method, diis_head, FP_PFm, fockm
   use converger_subs, only: diis_init, diis_update_emat, diis_get_new_fock, diis_finalise
   implicit none
   character(96) :: input
   logical :: all_energy
   integer :: i, s, n
   real(8) :: f(2,2)
   real(8), parameter :: r(5) = [1d0, 1d-3, 2d-2, 1d-5, 2d-5]
   ! Iteration 3 must not resurrect entry 1. Iterations 4 and 5 wrap.
   real(8), parameter :: expected(5) = [1d0, 2d0, 37d0/19d0, 4d0, 3d0]
   if (conver_method /= 2 .or. ad_cdiis_delta /= 0.01d0) error stop "Unexpected defaults"
   input = "&lio conver_method=7, ndiis=3, ad_cdiis_delta=0.02 /"
   read(input,nml=lio)
   if (conver_method /= 7 .or. ndiis /= 3 .or. ad_cdiis_delta /= 0.02d0) error stop "Input mismatch"
   input = "&lio ad_cdiis_delta=0.01 /"
   read(input,nml=lio)
   all_energy = .false.
   call converger_options_check(all_energy)
   call ediis_init(2,.true.)
   call diis_init(2,.true.)
   if (all_energy .or. allocated(energy_list) .or. allocated(BMAT)) error stop "Unexpected energy history"
   do i = 1, size(r)
      n = min(i,ndiis)
      diis_head = mod(diis_head,ndiis)+1
      FP_PFm(:,diis_head,1) = 0d0
      FP_PFm(:,diis_head,2) = r(i)
      do s = 1,2
         fockm(:,diis_head,s) = i*s
      enddo
      call diis_update_emat(i,n,2,.true.)
      do s = 1,2
         call diis_get_new_fock(f,n,2,s,.false.)
         if (.not. all(abs(f-expected(i)*s)<1d-10)) error stop "Unexpected Fock"
      enddo
   enddo
   call diis_finalise()
end program

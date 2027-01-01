! MAIN SUBROUTINE ----------------------------------------------------
! DFT calculation with gaussian basis sets
!---------------------------------------------------------------------
program liosolo

    use garcha_mod   , only : natom, nsol, Iz, writexyz
    use basis_data   , only : basis_set, fitting_set, int_basis
    use fileio_data  , only : verbose
    use fileio       , only : lio_logo
    use lio_interface, only : lio_defaults, read_options, read_coords, &
                              init_lio_common, liomain, lio_finalize

#ifdef SPHERICAL_CPU
    use spherical_cpu, only: spherical_energy
    use lionml_data, only: use_shells=>spherical
#endif
    implicit none
    logical :: spherical,external_basis,named_basis,bad_path
    character(len=20) :: argument, inpfile, inpcoords
    integer           :: ierr, i, narg
    real*8            :: dipxyz(3), escf

    ! Calls default values for variables.
    call lio_defaults()

    ! Reads command line arguments for LIO.
    external_basis=.false.
    named_basis=.false.
    bad_path=.false.
    spherical=.false.
    inpfile=""
    inpcoords=""
    narg=command_argument_count()
    do i=1, narg
        call get_command_argument(i,argument)
        select case(adjustl(argument))
            case("-spherical")
                spherical=.true.
            case("-i")
                call get_command_argument(i+1,inpfile,status=ierr)
                if (ierr/=0) bad_path=.true.
            case("-b")
                call get_command_argument(i+1,basis_set,status=ierr)
                if (ierr/=0) bad_path=.true.
                external_basis=.true.
                int_basis = .false.
            case("-bs")
                named_basis=.true.
                call get_command_argument(i+1,basis_set,status=ierr)
                if (ierr/=0) bad_path=.true.
            case("-fs")
                named_basis=.true.
                call get_command_argument(i+1,fitting_set,status=ierr)
                if (ierr/=0) bad_path=.true.
            case("-c")
                call get_command_argument(i+1,inpcoords,status=ierr)
                if (ierr/=0) bad_path=.true.
            case("-v")
                verbose = 4
            case default
        endselect
    enddo

    ! Prints LIO welcome message.
    call lio_logo()

    ! Reads options and coordinates files. Previously sets writexyz to false in
    ! order to avoid the qm.xyz file when not running MD.
    writexyz = .false.
    if (spherical) then
#ifdef SPHERICAL_CPU
        if (bad_path.or.len_trim(inpfile)==0.or.len_trim(inpcoords)==0) error stop "missing or truncated spherical path"
        if (external_basis.eqv.named_basis) error stop "Use either -b or -bs/-fs"
        use_shells=.true.
        call spherical_energy(inpfile,inpcoords)
        stop
#else
        error stop "Rebuild LIOsolo with cpu=1 cuda=0 precision=1 spherical=1"
#endif
    endif
    ierr = 0
    call read_options(inpfile, ierr)
    select case (ierr)
        case (-1,-4)
            write(*,'(A)')
            write(*,'(A)') "ERROR: &lio namelist is required for LIO-only runs."
            stop
        case (-3)
            write(*,'(A)') "ERROR: input file not found."
            stop
        case (1:) ! If .ge.1, there was an error in namelists.
            stop
        case default
    end select

#ifdef SPHERICAL_CPU
    if (use_shells) then
        if (bad_path.or.(external_basis.and.named_basis)) error stop "invalid spherical basis or path"
        call spherical_energy(inpfile,inpcoords)
        stop
    endif
#endif
    call read_coords(inpcoords)

    ! Initializes LIO. The last argument indicates LIO is being used alone.
    call init_lio_common(natom, Iz, nsol, 0)

    ! Calls main procedures.
    call liomain(escf, dipxyz)
    call lio_finalize()

end program liosolo

! Shared spherical CPU driver for LIOsolo and Amber. Do not expand real harmonics into the
! historical Cartesian s/p/d arrays or initialise the Cartesian G2G driver.
module spherical_cpu
   use omp_lib, only: omp_get_wtime
   use converger_subs, only: scf_diis_depth
   use converger_data, only: rho_diff,diis_error,diis_error_spin
   use iso_c_binding, only: c_signed_char
   use ieee_arithmetic, only: ieee_is_finite
   use shell_model, only: dp,shell,memo_cache,enumerate,native_grid,grid_values, &
                          integrals,plan_memo,build_packed,packed_j,diagonalize
   use shell_model, only: atomic_seed,sap_screening,xc_tile, partition_grid, local_shells
   use scf_extrapolation, only: scf_extrap_predict,scf_extrap_store,scf_extrap_reset
   use scf_extrapolation, only: ao_vec_to_lowdin_vec,lowdin_vec_to_ao_vec
   use shell_gradient, only: spherical_gradient
   use shell_solver, only: xc
   use typedef_operator, only: operator
   use typedef_cumat, only: cumat_r
   use converger_subs, only: converger_init,converger_setup,scf_update_spin,converger_finalise, &
                              scf_accept_density,scf_next_iteration,scf_progress
   use packed_storage_interface, only: sprepack,spunpack_rho
   use initial_guess_data, only: initial_guess
   use initial_guess_subs, only: initial_guess_1e,initial_guess_gwh
   use converger_data, only: nmax,told,etold,ndiis,conver_method,ad_cdiis_delta
   use garcha_mod, only: natom,nsol,iz,r,open,nunp,charge,iexch,igrid,igrid2,writeforces
   use basis_subs, only: inspect_basis,molecular_shells
   use basis_data, only: rmax,rmaxs,basis_set,int_basis,fitting_set
   use garcha_mod, only: ntatom,rqm,pc,writexyz,fcoord
   use lionml_data, only: atom_file,sap_file,spherical,shell_screen,shell_local,shell_frames,shell_restart,shell_save
   implicit none
   private
   public :: spherical_energy, spherical_amber_init, spherical_step, spherical_finish, get_gradient
   type tile_storage
      real(dp), allocatable :: values(:,:,:)
   end type
   type(molecular_shells), save :: model
   integer, save :: occ(2),n,m
   logical, save :: amber=.false.,first_output=.true.
   real(dp), allocatable, save :: grad(:,:),last_qm(:,:)
   ! The spherical driver owns one solve. Profile output is serialized.
   logical :: profiling=.false.
   integer :: profile_unit,profile_frame=0,tile_threads=1
   real(dp) :: section_start,xc_parts(4)
   integer(8) :: max_ao_bytes,max_work_bytes
contains
   subroutine profile_begin()
      character(16) :: flag
      integer :: stat
      call get_environment_variable("LIO_SCF_PROFILE",flag)
      profiling=flag=="1"
      if (.not.profiling) return
      profile_frame=profile_frame+1
      if (profile_frame==1) then
         open(newunit=profile_unit,file="scf_profile.tsv",status="replace",action="write",iostat=stat)
         if (stat/=0) error stop "cannot open scf_profile.tsv"
         write(profile_unit,'(a)') "frame"//achar(9)//"cycle"//achar(9)//"stage"//achar(9)//"seconds"// &
            achar(9)//"rss_KiB"//achar(9)//"peak_KiB"//achar(9)//"array_bytes"
      else
         open(newunit=profile_unit,file="scf_profile.tsv",position="append",action="write")
      endif
      section_start=omp_get_wtime()
   end subroutine

   subroutine profile_stage(cycle,label,bytes,duration)
      integer, intent(in) :: cycle
      character(*), intent(in) :: label
      integer(8), optional, intent(in) :: bytes
      real(dp), optional, intent(in) :: duration
      integer :: u,stat
      integer(8) :: rss,peak,payload
      real(dp) :: seconds
      character(128) :: line
      character, parameter :: tab=achar(9)
      if (.not.profiling) return
      seconds=omp_get_wtime()-section_start
      if (present(duration)) seconds=duration
      payload=0
      if (present(bytes)) payload=bytes
      rss=-1
      peak=-1
      open(newunit=u,file="/proc/self/status",status="old",action="read",iostat=stat)
      if (stat==0) then
         do
            read(u,'(a)',iostat=stat) line
            if (stat/=0) exit
            if (index(line,"VmHWM:")==1) read(line(7:),*) peak
            if (index(line,"VmRSS:")==1) read(line(7:),*) rss
            if (rss>=0.and.peak>=0) exit
         enddo
         close(u)
      endif
      write(profile_unit,'(i0,a,i0,3a,f0.8,3(a,i0))') profile_frame,tab,cycle,tab,label,tab,seconds,tab,rss,tab,peak,tab,payload
      flush(profile_unit)
      section_start=omp_get_wtime()
   end subroutine

   subroutine configure(input,expected)
      character(*), intent(in) :: input
      integer, intent(in) :: expected
      integer :: unit,stat,ndyn_steps,edyn_steps
      ! Strict subset until every option has a spherical implementation.
      namelist /lio/ natom,nsol,charge,open,nunp,iexch,igrid,igrid2,nmax,ndiis,told,etold,rmax,rmaxs, &
                     conver_method,ad_cdiis_delta,initial_guess,sap_file,atom_file, &
                     spherical,basis_set,int_basis,fitting_set,writeforces,shell_screen,shell_local,shell_frames, &
                     shell_restart,shell_save,writexyz,fcoord
      namelist /lionml/ ndyn_steps,edyn_steps
      initial_guess=3
      atom_file=""
      sap_file=""
      shell_restart=""
      shell_save=""
      shell_frames=1
      shell_screen=.false.
      shell_local=.false.
      natom=expected
      nsol=0
      ! Set before the namelist read so explicit tolerances take precedence.
      told=1.d-6
      etold=1.d-6
      ndyn_steps=0
      edyn_steps=0
      open(newunit=unit,file=input,status="old",action="read")
      read(unit,nml=lio,iostat=stat)
      if (stat/=0) error stop "invalid or unsupported spherical &lio option"
      rewind(unit)
      read(unit,nml=lionml,iostat=stat)
      close(unit)
      if (stat>0.or.ndyn_steps/=0.or.edyn_steps/=0.or.nsol<0.or.(nsol>0.and.shell_frames>1)) &
         error stop "invalid spherical options: use zero dynamics steps and one frame for external charges"
      if (.not.any(initial_guess==[0,2,3,4,5])) error stop "spherical initial_guess must be 0, 2, 3, 4 or 5"
      if ((initial_guess>=4).neqv.(atom_file/="")) error stop "use atom_file with initial_guess 4 or 5 only"
      if (initial_guess>=4.and.int_basis) error stop "atomic guesses require external basis"
      if (initial_guess/=3.and.sap_file/="") error stop "use sap_file with initial_guess=3 only"
      if (conver_method/=2.and.conver_method/=7) error stop "spherical SCF supports DIIS (2) or AD-CDIIS (7)"
      print '(a,i0)',"Spherical SCF conver_method=",conver_method
      if (.not.spherical.or.len_trim(basis_set)==0) error stop "missing spherical basis"
      if (int_basis.and.(shell_restart/="".or.shell_save/="")) &
         error stop "spherical checkpoints require a combined external basis file"
      if (expected>0) then
         if (natom/=expected.or.nsol/=0.or.shell_frames/=1.or.shell_save/="") &
            error stop "Amber supplies the atom list and frames; shell_save requires LIOsolo"
         if (shell_screen) error stop "Amber spherical gradients require the full grid"
      endif
      if (shell_local.and.shell_screen) error stop "choose only one spherical grid selection mode"
      if (writeforces.and.shell_screen) error stop "spherical gradients require the full grid"
      if (iexch/=9.or.igrid/=3.or.igrid2/=3) error stop "spherical CPU requires PBE and grid 3/3"
      if (shell_frames<1.or.natom<1.or.nunp<0.or.(.not.open.and.nunp/=0)) error stop "invalid spherical spin or atom count"
      if (.not.all(ieee_is_finite([told,etold,rmax,rmaxs])).or.min(told,etold,rmax)<=0.or. &
          rmaxs<0.or.rmaxs>rmax.or.nmax<2.or.ndiis<2) error stop "invalid spherical SCF settings"
   end subroutine

   subroutine setup_basis()
      integer :: stat,ne
      first_output=.true.
      call inspect_basis(basis_set,fitting_set,int_basis,iz,model,stat)
      if (stat/=0) error stop "invalid spherical basis"
      n=model%orbital%nsph
      m=model%auxiliary%nsph
      ne=sum(iz)-charge
      if (ne<1.or.nunp>ne.or.mod(ne-nunp,2)/=0.or.ne+nunp>2*n) error stop "invalid electron count"
      occ=[(ne+nunp)/2,(ne-nunp)/2]
      print *, "Spherical CPU PBE: orbitals, auxiliaries, alpha, beta",n,m,occ
      if (n>46340) error stop "packed index overflow"
      if (8.d0*m*m>1024.d0**3) error stop "spherical auxiliary metric exceeds 1 GiB"
      if (allocated(last_qm)) deallocate(last_qm)
      call scf_extrap_reset()
   end subroutine

   subroutine spherical_amber_init(input,atoms,qmcharge)
      character(*), intent(in) :: input
      integer, intent(in) :: atoms(:),qmcharge
      if (amber) error stop "spherical Amber driver already initialized"
      call configure(input,size(atoms))
      if (charge/=qmcharge) error stop "inconsistent Amber QM charge"
      allocate(iz(natom),rqm(natom,3))
      iz=atoms
      call setup_basis()
      if (writexyz) open(unit=18,file=fcoord,status="replace",action="write")
      amber=.true.
   end subroutine

   subroutine spherical_finish()
      use garcha_mod, only: v,Em,Rm
      if (amber.and.writexyz) close(18)
      if (allocated(grad)) deallocate(grad)
      if (allocated(iz)) deallocate(iz)
      if (allocated(rqm)) deallocate(rqm)
      if (allocated(r)) deallocate(r)
      if (allocated(pc)) deallocate(pc)
      if (allocated(v)) deallocate(v)
      if (allocated(Em)) deallocate(Em)
      if (allocated(Rm)) deallocate(Rm)
      model=molecular_shells()
      if (allocated(last_qm)) deallocate(last_qm)
      call scf_extrap_reset()
      amber=.false.
      spherical=.false.
   end subroutine

   subroutine get_gradient(values,offset)
      real(dp), intent(out) :: values(:,:)
      integer, intent(in) :: offset
      if (.not.allocated(grad)) error stop "missing spherical gradient"
      values=grad(:,offset+1:offset+size(values,2))
   end subroutine

   subroutine spherical_energy(input,coords)
      use lio_interface, only: read_coords
      character(20), intent(in) :: input,coords
      integer :: unit,frame
      logical :: exists
      real(dp) :: energy
      call configure(input,0)
      inquire(file=coords,exist=exists)
      if (.not.exists) error stop "missing coordinates"
      if (shell_frames==1) then
         call read_coords(coords)
      else
         ntatom=natom
         allocate(iz(natom),r(natom,3),rqm(natom,3))
         open(newunit=unit,file=coords,status="old",action="read")
         call read_frame(unit,.true.)
      endif
      call setup_basis()
      do frame=1,shell_frames
         if (frame>1) call read_frame(unit,.false.)
         if (shell_frames>1) print '(a,i0)',"Spherical frame ",frame
         call spherical_step(energy,shell_frames>1,frame==shell_frames)
      enddo
      if (shell_frames>1) close(unit)
      call spherical_finish()
   end subroutine

   subroutine spherical_step(energy,predict,last)
      real(dp), intent(out) :: energy
      logical, intent(in) :: predict,last
      type(shell), allocatable :: orb(:),aux(:)
      type(xc_tile), allocatable :: tiles(:)
      type(memo_cache) :: cache
      integer :: i,j,ng,output
      integer, allocatable :: owner(:)
      integer(8) :: bytes
      character(256) :: save_path
      real(dp) :: enuc,dist
      real(dp), allocatable :: xyz(:,:),s(:,:),t(:,:),v(:,:),metric(:,:),empty(:,:,:),points(:,:),weights(:)
      real(dp), allocatable :: raw(:),charges(:)
      integer(c_signed_char), allocatable :: mask(:,:)
      call profile_begin()
      if (shell_local) then
         call configure_tile_threads()
         if (profiling) print '(a,i0)',"Spherical XC tile workers requested: ",tile_threads
      endif
      save_path=""
      if (last) save_path=shell_save
      if (allocated(grad)) deallocate(grad)
      allocate(grad(3,ntatom),charges(ntatom))
      charges(:natom)=real(iz,dp)
      if (nsol>0) charges(natom+1:)=pc(natom+1:)
      if (.not.all(ieee_is_finite(charges))) error stop "invalid external charge"
      xyz=transpose(r)
      if (.not.all(ieee_is_finite(xyz))) error stop "invalid coordinates"
      enuc=0
      do i=1,ntatom
         do j=1,min(i-1,natom)
            dist=norm2(xyz(:,i)-xyz(:,j))
            if (dist<1.d-10) error stop "coincident nuclei"
            enuc=enuc+charges(i)*charges(j)/dist
         enddo
      enddo
      call enumerate(model%orbital,iz,xyz,orb)
      call enumerate(model%auxiliary,iz,xyz,aux)
      call plan_memo(orb,m,.true.,cache,bytes)
      if (bytes>4_8*1024**3) error stop "spherical MEMO tables exceed 4 GiB"
      call profile_stage(0,"geometry_and_plan")
      call native_grid(orb,iz,xyz,shell_screen,points,weights,mask,ng,owner,raw)
      call profile_stage(0,"grid",8_8*(size(points)+size(weights)+size(raw))+4_8*size(owner)+size(mask,kind=8))
      if (shell_local) call partition_grid(orb,points(:,:ng),weights(:ng),owner(:ng),raw(:ng),tiles)
      call profile_stage(0,"partition")
      allocate(s(n,n),t(n,n),v(n,n),metric(m,m),empty(0,0,0))
      call integrals(orb,aux,xyz,iz,s,t,v,empty,metric,charges)
      call profile_stage(0,"integrals",8_8*(3_8*n*n+int(m,8)*m))
      call build_packed(orb,aux,cache)
      call profile_stage(0,"memo",bytes)
      call iterate(orb,aux,tiles,xyz,charges,owner(:ng),raw(:ng),grad,cache,metric,s,t+v,enuc,occ, &
                   points(:,:ng),weights(:ng),mask(:,:ng),predict, &
                   basis_set,shell_restart,save_path,energy)
      shell_restart=""
      if (amber) print '(a,i0)',"Spherical MM sites ",nsol
      if (writeforces) then
         if (first_output) then
            open(newunit=output,file="forces",status="replace",action="write")
         else
            open(newunit=output,file="forces",position="append",action="write")
         endif
         first_output=.false.
         do i=1,ntatom
            write(output,'(i8,3es24.14)') i,grad(:,i)
         enddo
         close(output)
      endif
   end subroutine

   subroutine read_frame(unit,first)
      use lio_interface, only: recenter_coords
      use constants_mod, only: bohr
      use garcha_mod, only: rqm
      integer, intent(in) :: unit
      logical, intent(in) :: first
      integer :: count,z,i,stat
      character(1024) :: line
      read(unit,*,iostat=stat) count
      if (stat/=0) error stop "missing spherical XYZ frame"
      if (count/=natom) error stop "spherical XYZ atom count changed"
      read(unit,'(a)',iostat=stat) line
      if (stat/=0) error stop "missing spherical XYZ comment"
      do i=1,natom
         read(unit,'(a)',iostat=stat) line
         if (stat/=0) error stop "missing spherical XYZ coordinates"
         read(line,*,iostat=stat) z,rqm(i,:)
         if (stat/=0) error stop "invalid spherical XYZ frame"
         if (first) iz(i)=z
         if (z/=iz(i)) error stop "spherical XYZ atom order changed"
      enddo
      rqm=rqm/bohr
      r=rqm
      call recenter_coords(rqm,r,natom,0)
   end subroutine

   ! Keep BLAS single-threaded when independent tiles occupy the team.
   ! Limit automatic concurrency to the validated four-worker memory budget.
   subroutine configure_tile_threads()
      use omp_lib, only: omp_get_max_threads
      use openblas_interface, only: openblas_get_num_threads
      character(32) :: value
      integer :: status
      tile_threads=1
      call get_environment_variable("LIO_XC_TILE_THREADS",value,status=status)
      if (status==1.or.len_trim(value)==0) then
         if (openblas_get_num_threads()==1) tile_threads=min(4,omp_get_max_threads())
         return
      endif
      if (status/=0.or.verify(trim(value),"0123456789")/=0) error stop "Invalid LIO_XC_TILE_THREADS"
      read(value,*,iostat=status) tile_threads
      if (status/=0.or.tile_threads<1) error stop "Invalid LIO_XC_TILE_THREADS"
      tile_threads=min(tile_threads,omp_get_max_threads())
      if (tile_threads>1.and.openblas_get_num_threads()/=1) &
         error stop "Set OPENBLAS_NUM_THREADS=1 for parallel XC tiles"
   end subroutine

   ! Use at most one eighth of available RAM and cgroup headroom.
   ! Missing host accounting leaves the streaming implementation in use.
   integer(8) function tile_budget() result(bytes)
      integer :: u,stat
      integer(8) :: available,limit,used
      character(256) :: line
      bytes=0
      open(newunit=u,file="/proc/meminfo",status="old",action="read",iostat=stat)
      if (stat/=0) return
      do
         read(u,'(a)',iostat=stat) line
         if (stat/=0) exit
         if (index(line,"MemAvailable:")==1) then
            read(line(14:),*,iostat=stat) available
            if (stat==0) bytes=min(96_8*1024**2,available*128_8)
            exit
         endif
      enddo
      close(u)
      open(newunit=u,file="/sys/fs/cgroup/memory.max",status="old",action="read",iostat=stat)
      if (stat/=0) return
      read(u,'(a)',iostat=stat) line
      close(u)
      if (stat/=0.or.line=="max") return
      read(line,*,iostat=stat) limit
      if (stat/=0) return
      open(newunit=u,file="/sys/fs/cgroup/memory.current",status="old",action="read",iostat=stat)
      if (stat/=0) return
      read(u,*,iostat=stat) used
      close(u)
      if (stat==0) bytes=min(bytes,max(0_8,limit-used)/8)
   end function

   subroutine plan_tiles(tiles,budget,saved)
      type(xc_tile), intent(in) :: tiles(:)
      integer(8), intent(in) :: budget
      type(tile_storage), allocatable, intent(out) :: saved(:)
      integer(8) :: total,bytes
      integer :: i,last
      total=0
      last=0
      bytes=0
      do i=1,size(tiles)
         total=total+32_8*(tiles(i)%hi-tiles(i)%lo+1)*size(tiles(i)%ao)
         if (total<=budget) then
            last=i
            bytes=total
         endif
      enddo
      ! Avoid retaining a negligible fraction of a large grid.
      if (4*bytes<total) last=0
      allocate(saved(last))
      if (profiling) call profile_stage(0,"xc_cache",merge(bytes,0_8,last>0))
   end subroutine

   subroutine local_xc(orb,tiles,points,weights,p,exc,vx,saved)
      type(tile_storage), intent(inout) :: saved(:)
      type(shell), intent(in) :: orb(:)
      type(xc_tile), intent(in) :: tiles(:)
      real(dp), intent(in) :: points(:,:),weights(:),p(:,:,:)
      real(dp), intent(out) :: exc,vx(:,:,:)
      real(dp), allocatable :: ao(:,:,:),rho(:,:,:),dv(:,:,:),density(:,:,:)
      integer(c_signed_char) :: empty(0,0)
      type(shell), allocatable :: local(:)
      real(dp) :: part,tick,parts(4)
      integer :: b,i,j,m,n
      exc=0
      vx=0
      ! Each worker owns one tile. Only the final scatter touches shared
      ! matrices. Ordered accumulation preserves the serial summation order.
      !$omp parallel do if(tile_threads>1) num_threads(tile_threads) schedule(dynamic,1) ordered &
      !$omp& default(none) shared(saved,orb,tiles,points,weights,p,exc,vx,profiling,xc_parts,max_ao_bytes,max_work_bytes) &
      !$omp& private(i,j,m,n,ao,rho,dv,density,local,empty,part,tick,parts)
      do b=1,size(tiles)
         associate(t=>tiles(b))
            m=size(t%ao)
            if (m==0) cycle
            n=t%hi-t%lo+1
            allocate(rho(4,n,2),dv(m,m,2),density(m,m,2))
            density=p(t%ao,t%ao,:)
            if (profiling) tick=omp_get_wtime()
            ! A tile belongs to exactly one worker until the loop barrier.
            if (b<=size(saved)) call move_alloc(saved(b)%values,ao)
            if (.not.allocated(ao)) then
               call local_shells(orb,t,local)
               allocate(ao(n,m,0:3))
               call grid_values(local,points(:,t%lo:t%hi),ao,empty)
            endif
            if (profiling) then
               parts=0
               parts(1)=omp_get_wtime()-tick
               call xc(ao,weights(t%lo:t%hi),density,rho,part,dv,timing=parts(2:4))
            else
               call xc(ao,weights(t%lo:t%hi),density,rho,part,dv)
            endif
            !$omp ordered
            if (profiling) then
               xc_parts=xc_parts+parts
               max_ao_bytes=max(max_ao_bytes,32_8*n*m)
               max_work_bytes=max(max_work_bytes,8_8*(16_8*n+4_8*m*m+int(n,8)*m))
            endif
            exc=exc+part
            do j=1,m
               do i=1,m
                  vx(t%ao(i),t%ao(j),:)=vx(t%ao(i),t%ao(j),:)+dv(i,j,:)
               enddo
            enddo
            !$omp end ordered
            if (b<=size(saved)) then
               call move_alloc(ao,saved(b)%values)
            else
               deallocate(ao)
            endif
            deallocate(rho,dv,density)
         end associate
      enddo
      !$omp end parallel do
   end subroutine

   subroutine iterate(orb,aux,tiles,xyz,charges,owner,raw,grad,cache,metric,s,h,enuc,occ,points,weights,mask, &
                      predict,basis,restart,save_path,energy)
      real(dp), intent(out) :: energy
      type(xc_tile), allocatable, intent(in) :: tiles(:)
      type(shell), intent(in) :: aux(:)
      real(dp), intent(in) :: xyz(:,:),raw(:),charges(:)
      integer, intent(in) :: owner(:)
      real(dp), intent(out) :: grad(:,:)
      real(dp), allocatable :: fit(:)
      character(*), intent(in) :: basis,restart,save_path
      logical, intent(in) :: predict
      type(shell), intent(in) :: orb(:)
      type(memo_cache), intent(in) :: cache
      real(dp), intent(in) :: metric(:,:),s(:,:),h(:,:),enuc,points(:,:),weights(:)
      integer, intent(in) :: occ(2)
      integer(c_signed_char), intent(in) :: mask(:,:)
      type(operator) :: dens(2),fock(2)
      type(cumat_r) :: xm,ym
      real(dp), allocatable :: x(:,:),c(:,:),coef(:,:),eig(:),p(:,:,:),total(:,:),j(:,:),vx(:,:,:),f(:,:)
      real(dp), allocatable :: ao(:,:,:),rho(:,:,:),dv(:,:,:)
      real(dp), allocatable :: lowdin(:,:),vectors(:,:)
      real(dp), allocatable :: old_density(:),alpha(:),beta(:),hvec(:)
      type(tile_storage), allocatable :: saved(:)
      logical :: converged,switched,keep_grid,used_pseudo,seeded
      logical :: trace_scf,repeated
      integer :: used_order
      character(8) :: trace_flag,reason
      real(dp) :: gaps(2),started,de,elapsed
      real(dp) :: electrons(2),sz,s2
      real(dp) :: exc,part,ej,previous,gap,next_gap,factor
      integer :: n,i,k,iter,lo,hi,nb,spins,np,first,last,streak(2)
      n=size(s,1)
      allocate(fit(size(metric,1)))
      spins=merge(2,1,open)
      factor=real(3-spins,dp)
      allocate(old_density(n*(n+1)/2),eig(n),c(n,n),coef(n,n),p(n,n,2),j(n,n),vx(n,n,2),dv(n,n,2))
      x=s
      call diagonalize(x,eig)
      if (minval(eig)<1.d-9) error stop "linearly dependent orbitals"
      if (predict.or.restart/="".or.save_path/="") vectors=x
      do i=1,n
         x(:,i)=x(:,i)/sqrt(eig(i))
      enddo
      call xm%init(n,x)
      call ym%init(n,matmul(s,x))
      ! Closed-shell operators hold total density, XC uses spin densities.
      np=size(old_density)
      allocate(alpha(np),beta(np))
      call profile_stage(0,"orthogonalization")
      seeded=.false.
      repeated=.false.
      if (allocated(vectors)) then
         lowdin=matmul(x,transpose(vectors))
         if (restart/="") then
            call checkpoint(restart,basis,n,occ,lowdin,alpha,beta,.true.)
            old_density=alpha
            if (open) old_density=alpha+beta
            seeded=.true.
         else if (predict) then
            if (allocated(last_qm)) repeated=all(last_qm==r(:natom,:))
            call scf_extrap_predict(n,np,old_density,alpha,beta,open,r(:natom,:),natom,lowdin,seeded,repeated,used_order)
            if (seeded) print '(a,i0,a)',"Spherical ASPC order=",used_order, &
               trim(merge(" (repeated QM geometry)","                       ",repeated))
         endif
      endif
      nb=min(4096,size(weights))
      ! Reuse small grids. On larger systems keep only one AO tile.
      keep_grid=32_8*n*size(weights)<=256_8*1024**2
      if (allocated(tiles)) then
         call plan_tiles(tiles,tile_budget(),saved)
      else
         allocate(ao(merge(size(weights),nb,keep_grid),n,0:3),rho(4,nb,2))
         if (keep_grid) call grid_values(orb,points,ao,mask)
      endif
      if (.not.seeded) then
         started=omp_get_wtime()
         print '(a,i0)',"Spherical cold start initial_guess=",initial_guess
         if (initial_guess>=4) then
            call atomic_seed(atom_file,basis,iz,model%orbital%first_sph,s,occ,initial_guess==4,p)
         endif
         if (initial_guess==5) then
            ! One unpolarized PBE build from neutral atoms, outside DIIS history.
            call build_potential()
            f=h+j+vx(:,:,1)
         endif
      endif
      if (.not.seeded.and.initial_guess/=4) then
         allocate(hvec(np))
         if (initial_guess==5) then
            call sprepack("L",n,hvec,f)
         else
            call sprepack("L",n,hvec,h)
         endif
         if (initial_guess==3) call sap_screening(sap_file,iz,xyz,aux,metric,cache,hvec)
         if (initial_guess==2) then
            call initial_guess_gwh(n,np,occ(1),occ(2),open,hvec,s,x,old_density,alpha,beta)
         else
            call initial_guess_1e(n,np,occ(1),occ(2),open,hvec,x,old_density,alpha,beta)
         endif
         deallocate(hvec)
      endif
      if (.not.seeded.and.initial_guess==4) then
         call dens(1)%Sets_data_AO(p(:,:,1)*factor)
         if (open) call dens(2)%Sets_data_AO(p(:,:,2))
      else if (open) then
         call spunpack_rho("L",n,alpha,c)
         call dens(1)%Sets_data_AO(c)
         call spunpack_rho("L",n,beta,c)
         call dens(2)%Sets_data_AO(c)
      else
         call spunpack_rho("L",n,old_density,c)
         call dens(1)%Sets_data_AO(c)
      endif
      call get_environment_variable("LIO_SPHERICAL_TRACE",trace_flag)
      trace_scf=trace_flag=="1"
      if (trace_scf.and..not.seeded) print '(a,f12.6)',"Spherical guess seconds ",omp_get_wtime()-started
      call profile_stage(0,"guess")
      call converger_init(n,open)
      ! Packed densities use doubled off-diagonals. Seed convergence
      ! with the raw total density, as in the original spherical driver.
      total=dens(1)%data_AO
      if (open) total=total+dens(2)%data_AO
      call sprepack("L",n,old_density,total)
      streak=0
      previous=1.d20
      gap=10
      switched=.false.
      call profile_stage(0,"converger",8_8*spins*ndiis*n*n)
      iter=0
      converged=.false.
      if (trace_scf) print '(a)',"SPH_SCF iter E abs_dE dRho comm comm_a comm_b gap_a gap_b S2 depth seconds stop"
      do while (scf_next_iteration(iter,converged))
         started=omp_get_wtime()
         if (profiling) section_start=started
         gaps=-1
         p(:,:,1)=dens(1)%data_AO/factor
         if (open) then
            p(:,:,2)=dens(2)%data_AO
         else
            p(:,:,2)=p(:,:,1)
         endif
         call build_potential(iter)
         energy=enuc+sum(total*h)+ej+exc
         if (.not.ieee_is_finite(energy)) error stop "nonfinite spherical energy"
         do k=1,spins
            f=h+j+vx(:,:,k)
            call fock(k)%Sets_data_AO(f)
         enddo
         call profile_stage(iter,"assemble_fock")
         if (open) then
            call converger_setup(iter,n,dens(1),fock(1),energy,xm,ym,dens(2),fock(2))
         else
            call converger_setup(iter,n,dens(1),fock(1),energy,xm,ym)
         endif
         call profile_stage(iter,"converger_setup")
         next_gap=huge(1._dp)
         do k=1,spins
            call scf_update_spin(iter,k,occ(k),factor,gap,xm,fock(k),dens(k), &
                                 c,coef,eig,full_transform=.true.,allow_pseudo=.false., &
                                 streak=streak(k),used_pseudo=used_pseudo)
            if (occ(k)>0.and.occ(k)<n) then
               gaps(k)=eig(occ(k)+1)-eig(occ(k))
               next_gap=min(next_gap,gaps(k))
            endif
            if (.not.all(ieee_is_finite(dens(k)%data_AO))) error stop "nonfinite density"
         enddo
         call profile_stage(iter,"spin_update_diag")
         total=dens(1)%data_AO
         if (open) total=total+dens(2)%data_AO
         call scf_accept_density(old_density,total,previous,energy,iter,converged,open,switched)
         if (iter==1) converged=.false.
         elapsed=omp_get_wtime()-started
         call profile_stage(iter,"accept_density")
         call profile_stage(iter,"cycle_total",duration=elapsed)
         call scf_progress(iter,energy,previous,elapsed,converged)
         if (trace_scf) then
            de=merge(abs(energy-previous),-1._dp,iter>1)
            s2=0
            if (open) then
               sz=0.5_dp*(occ(1)-occ(2))
               s2=sz*(sz+1)+occ(2)-sum(matmul(dens(1)%data_AO,s)*matmul(s,dens(2)%data_AO))
            endif
            reason="continue"
            if (converged) reason=merge("direct ","relaxed",rho_diff<told)
            print '(a,i0,9(1x,es24.15),1x,i0,1x,f12.6,1x,a)',"SPH_SCF ",iter,energy,de,rho_diff, &
               diis_error,diis_error_spin(1),merge(diis_error_spin(2),-1._dp,open),gaps,s2, &
               scf_diis_depth(iter),elapsed,trim(reason)
         endif
         previous=energy
         gap=next_gap
      enddo
      if (allocated(saved)) deallocate(saved)
      call profile_stage(iter,"loop_exit")
      call converger_finalise()
      call xm%destroy()
      call ym%destroy()
      if (.not.converged) error stop "spherical SCF did not converge"
      if (writeforces.or.amber) then
         if (any(maxval(abs(metric),dim=1)==0)) error stop "spherical gradient requires full metric rank"
         block
            real(dp) :: times(3)
            call spherical_gradient(orb,aux,tiles,xyz,iz,charges,p,h,j,vx,fit,cache%limits(2), &
                                    points,weights,owner,raw,grad,tile_threads,times)
            call profile_stage(iter,"gradient.pairs",duration=times(1))
            call profile_stage(iter,"gradient.metric",duration=times(2))
            call profile_stage(iter,"gradient.xc",duration=times(3))
         end block
      endif
      if (profiling) close(profile_unit)
      electrons=sum(dens(1)%data_AO*s)/factor
      s2=0
      if (open) then
         electrons(2)=sum(dens(2)%data_AO*s)
         sz=0.5_dp*(occ(1)-occ(2))
         s2=sz*(sz+1)+occ(2)-sum(matmul(dens(1)%data_AO,s)*matmul(s,dens(2)%data_AO))
      endif
      if (.not.all(ieee_is_finite([electrons,s2])).or.maxval(abs(electrons-occ))>1.d-6) &
         error stop "invalid spherical spin populations"
      print '(a,3f19.10)',"Spherical Nalpha Nbeta S2 ",electrons,s2
      if (predict.or.save_path/="") then
         ! The extrapolator expects doubled off-diagonals in packed AO input.
         do k=1,spins
            c=dens(k)%data_AO+transpose(dens(k)%data_AO)
            do i=1,n
               c(i,i)=dens(k)%data_AO(i,i)
            enddo
            if (k==1) then
               call sprepack("L",n,alpha,c)
            else
               call sprepack("L",n,beta,c)
            endif
         enddo
         old_density=alpha
         if (open) old_density=alpha+beta
         lowdin=matmul(s,lowdin)
         if (save_path/="") call checkpoint(save_path,basis,n,occ,lowdin,alpha,beta,.false.)
         if (predict) then
            call scf_extrap_store(n,np,old_density,alpha,beta,open,r(:natom,:),natom,lowdin,repeated)
            last_qm=r(:natom,:)
         endif
      endif
      print '(a,f24.12)',"Spherical PBE energy (Eh) ",energy
   contains
      subroutine build_potential(cycle)
         integer, optional, intent(in) :: cycle
         real(dp) :: tick
         character(16) :: prefix
         total=sum(p,dim=3)
         call packed_j(cache,total,metric,j,ej,fit)
         if (profiling.and.present(cycle)) then
            call profile_stage(cycle,"ri_j_and_density_setup")
            tick=section_start
            xc_parts=0
            max_ao_bytes=0
            max_work_bytes=0
         endif
         if (allocated(tiles)) then
            call local_xc(orb,tiles,points,weights,p,exc,vx,saved)
         else
            exc=0
            vx=0
            do lo=1,size(weights),nb
               hi=min(lo+nb-1,size(weights))
               first=merge(lo,1,keep_grid)
               last=first+hi-lo
               if (.not.keep_grid) call grid_values(orb,points(:,lo:hi),ao(:last,:,:),mask(:,lo:hi))
               call xc(ao(first:last,:,:),weights(lo:hi),p,rho(:,:hi-lo+1,:),part,dv)
               exc=exc+part
               vx=vx+dv
            enddo
         endif
         if (profiling.and.present(cycle)) then
            call profile_stage(cycle,"xc_total",duration=omp_get_wtime()-tick)
            if (allocated(tiles)) then
               prefix="xc."
               if (tile_threads>1) prefix="xc.worker."
               call profile_stage(cycle,trim(prefix)//"ao",max_ao_bytes,duration=xc_parts(1))
               call profile_stage(cycle,trim(prefix)//"density",max_work_bytes,duration=xc_parts(2))
               call profile_stage(cycle,trim(prefix)//"pbe",duration=xc_parts(3))
               call profile_stage(cycle,trim(prefix)//"fock",duration=xc_parts(4))
            endif
         endif
      end subroutine
   end subroutine

   ! Store a single converged guess in symmetric Lowdin coordinates.
   ! A native stream keeps this format distinct from Cartesian restarts.
   subroutine checkpoint(path,basis,n,occ,transform,alpha,beta,loading)
      character(*), intent(in) :: path,basis
      integer, intent(in) :: n,occ(2)
      logical, intent(in) :: loading
      real(dp), intent(in) :: transform(:,:)
      real(dp), intent(inout) :: alpha(:),beta(:)
      character(:), allocatable :: source,saved
      character(8), parameter :: version="LIOSPH01"
      character(8) :: tag
      integer :: u,stat,bytes,header(6),expected(6),atoms(natom),np,k,i,channels
      real(dp), allocatable :: packed(:,:)
      real(dp) :: trace
      inquire(file=basis,size=bytes)
      if (bytes<1.or.bytes>64*1024**2) error stop "invalid checkpoint basis size"
      allocate(character(bytes) :: source,saved)
      open(newunit=u,file=basis,status="old",access="stream",form="unformatted",action="read")
      read(u) source
      close(u)
      np=size(alpha)
      channels=merge(2,1,open)
      expected=[natom,n,occ,channels,bytes]
      allocate(packed(np,channels))
      if (loading) then
         open(newunit=u,file=path,status="old",access="stream",form="unformatted",action="read")
         read(u,iostat=stat) tag,header
         if (stat/=0) error stop "invalid spherical checkpoint"
         if (tag/=version.or.any(header/=expected)) error stop "incompatible spherical checkpoint"
         read(u,iostat=stat) atoms,saved,packed
         if (stat/=0) error stop "truncated spherical checkpoint"
         close(u)
         if (any(atoms/=iz).or.saved/=source) error stop "checkpoint atom order or basis changed"
         if (.not.all(ieee_is_finite(packed))) error stop "nonfinite checkpoint density"
         do k=1,channels
            trace=0
            do i=1,n
               trace=trace+packed(i+(2*n-i)*(i-1)/2,k)
            enddo
            if (abs(trace-merge(occ(k),sum(occ),open))>1.d-6) error stop "invalid checkpoint occupation"
         enddo
         call lowdin_vec_to_ao_vec(n,np,packed(:,1),transform,alpha)
         if (open) call lowdin_vec_to_ao_vec(n,np,packed(:,2),transform,beta)
      else
         call ao_vec_to_lowdin_vec(n,np,alpha,transform,packed(:,1))
         if (open) call ao_vec_to_lowdin_vec(n,np,beta,transform,packed(:,2))
         open(newunit=u,file=path,status="new",access="stream",form="unformatted",action="write")
         write(u) version,expected,iz,source,packed
         close(u)
      endif
   end subroutine
end module

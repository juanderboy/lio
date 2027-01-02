from pathlib import Path
src=Path('base/lioamber/spherical')
dst=Path('pilot/lioamber/spherical')
s=(src/'spherical_cpu.f90').read_text()
s=s.replace('      call iterate(orb,aux,tiles,xyz,charges,owner(:ng)', '''      if (.not.allocated(tiles)) error stop "pilot requires shell_local"
      block
         use basis_subs, only: normalized_contractions,cartesian_powers,cartesian_to_spherical
         use garcha_mod, only: rm2
         integer :: ii,ll,rc
         integer, allocatable :: powers(:,:)
         real(dp), allocatable :: coef(:,:),tr(:,:)
         call pilot_begin()
         do ii=1,size(orb)
            associate(q=>orb(ii))
               ll=q%basis%l
               call normalized_contractions(q%basis,coef,rc)
               if (rc/=0.or.ll>3) error stop "pilot supports s-f"
               tr=cartesian_to_spherical(ll)
               powers=cartesian_powers(ll)
               call pilot_shell(ll,q%first-1,q%atom,size(coef,1),size(coef,2),q%center,q%basis%exponents,coef,powers,tr)
            end associate
         enddo
         do ii=1,size(tiles)
            associate(b=>tiles(ii))
               call pilot_tile(b%lo-1,b%hi-b%lo+1,size(b%ao),b%ao-1)
            end associate
         enddo
         call pilot_grid(n,ng,natom,points,weights,owner,raw,xyz,rm2(iz),bytes+8_8*(2_8*n*n+int(m,8)*m+3*natom))
      end block
      call iterate(orb,aux,tiles,xyz,charges,owner(:ng)''').replace('basis_set,shell_restart,save_path,energy)','basis_set,shell_restart,save_path,energy)\n      call pilot_end()')
s=s.replace('call plan_tiles(tiles,tile_budget(),saved)','! CUDA owns the geometry cache.').replace('call local_xc(orb,tiles,points,weights,p,exc,vx,saved)','call pilot_eval(p,exc,vx,grad,0)')
s=s.replace('if (allocated(tiles)) then\n               prefix="xc."','if (allocated(saved)) then\n               prefix="xc."')
for marker in ("call pilot_begin()", "call pilot_end()", "call pilot_eval(", "call pilot_grid(", "Effective thresholds"):
    if s.count(marker) != 1:
        raise RuntimeError(f"Unexpected spherical driver layout for {marker}")
(dst/'spherical_cpu.f90').write_text(s)
s=(src/'shell_gradient.f90').read_text()
a=s.index('      call becke_geometry(xyz,z,geometry)',s.index('   subroutine spherical_gradient('))
b=s.index('      if (present(timing))',a)
s=s[:a]+'''      block
         real(dp) :: unused_e,unused_v(1)
         call pilot_eval(p,unused_e,unused_v,grad,1)
      end block
'''+s[b:]
(dst/'shell_gradient.f90').write_text(s)

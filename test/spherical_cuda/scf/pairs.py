from pathlib import Path

def overlay(s):
    s=s.replace("   type fit_source\n", """   type pair_buffer
      integer :: counts(7)
      integer, allocatable :: start(:,:,:),atoms(:,:)
      real(dp), allocatable :: pairs(:,:),weights(:)
   end type
   type fit_source
""")
    a=s.index("   ! Keep site order")
    b=s.index("   ! Like intsolG",a)
    s=s[:a]+Path(__file__).with_name("pair.inc").read_text()+"\n"+s[b:]
    s=s.replace("cut,grad,last_scalar)\n      integer, intent(in) :: last_scalar", """cut,grad,buf,row,col)
      type(pair_buffer),intent(inout) :: buf
      integer,intent(in) :: row,col
      integer :: idx,pos,deg""")
    a=s.index("            do site=1,last_scalar")
    b=s.index("            ! Apply the same primitive",a)
    s=s[:a]+"""            ! One disjoint interval per shell pair. The CPU RI term uses the same dw.
            idx=(j-1)*size(ca,1)+i-1
            pos=buf%start(2,row,col)+idx*(n+1)*(n+2)*(n+3)
            idx=buf%start(1,row,col)+idx
            buf%pairs(:,idx)=[center,p]
            ! A negative first index excludes only the RI contribution.
            buf%atoms(:,idx)=[merge(ia-1,-ia,rexp<cut),ib-1]
            do deg=0,n
               do z=0,deg
                  do y=0,deg-z
                     x=deg-y-z
                     buf%weights(pos:pos+5)=dw(:,x,y,z)
                     pos=pos+6
                  enddo
               enddo
            enddo
"""+s[b:]
    s=s.replace("integer :: nt,last_scalar","integer :: nt\n      type(pair_buffer) :: buf")
    a=s.index("      ! Keep small embeddings")
    b=s.index("      call prepare_fit",a)
    s=s[:a]+"      call plan_pairs(orb,buf)\n"+s[b:]
    s=s.replace("cut,grad,last_scalar)","cut,grad,buf,i,b)")
    s=s.replace("      after_pairs=omp_get_wtime()", """      call accumulate_sites(buf,xyz,charges,sources,grad)
      after_pairs=omp_get_wtime()""")
    if "last_scalar" in s or s.count("call accumulate_sites(")!=1:
        raise RuntimeError("Unexpected spherical pair driver")
    s=s.replace('                     site=src%atom','                     if(n<=5.and.src%l<=2) cycle\n                     site=src%atom')
    s=s.replace("if (rexp<cut) then","if (rexp<cut.and.(n>5.or.maxn-n>2)) then")
    s=s.replace("   integer, parameter :: site_block=64","   public :: pair_bytes")
    s=s.replace("      after_pairs=omp_get_wtime()", """      deallocate(buf%pairs,buf%atoms,buf%weights,buf%start)
      after_pairs=omp_get_wtime()""")
    return s



if __name__ == "__main__":
    src = Path("pilot/lioamber/spherical")
    gradient = src / "shell_gradient.f90"
    driver = src / "spherical_cpu.f90"
    original = driver.read_text()
    marker = "rm2(iz),bytes+8_8*(2_8*n*n+int(m,8)*m+3*natom))"
    if original.count(marker) != 1:
        raise RuntimeError("Expected one CUDA geometry reservation")
    updated = original.replace("use shell_gradient, only: spherical_gradient",
                               "use shell_gradient, only: spherical_gradient,pair_bytes")
    updated = updated.replace(marker, "rm2(iz), &\n            bytes+8_8*(2_8*n*n+int(m,8)*m+3*natom)+pair_bytes(orb,aux,ntatom))")
    gradient.write_text(overlay(gradient.read_text()))
    driver.write_text(updated)

"""Apply only to the isolated pilot tree created by run.sh."""
from pathlib import Path

src = Path("pilot/lioamber")
one = src / "faint_cpu/one_electron.f90"
s = one.read_text()
s=s.replace('nnuc,block)\n','nnuc,block,packed)\n   real(dp),optional,intent(in)::packed(:)\n',1)
s=s.replace('   call attraction(p,center,sites,charges,nnuc,r)','''   if(present(packed)) then
      block
        integer :: deg,idx,span
        span=(n+1)*(n+2)*(n+3)/6
        idx=0
        do deg=0,n
          do z=0,deg
            do y=0,deg-z
              x=deg-y-z
              idx=idx+1
              r(x,y,z,1)=packed(idx)
              r(x,y,z,2)=packed(span+idx)
            enddo
          enddo
        enddo
      end block
   else
      call attraction(p,center,sites,charges,nnuc,r)
   endif''')
s=s.replace('block,status,axis)','block,status,axis,packed)\n   real(dp), optional,intent(in)::packed(:)\n   integer :: width,start')
s=s.replace('   cart = 0','   width=(left%l+right%l+1)*(left%l+right%l+2)*(left%l+right%l+3)/3\n   cart = 0')
s=s.replace('         else\n            call primitive_pair(a,b,left%exponents(i),right%exponents(j),pa,pb,sites,charges,nnuc,pair)','''         else if(present(packed)) then
            start=1+((j-1)*size(ca,1)+i-1)*width
            call primitive_pair(a,b,left%exponents(i),right%exponents(j),pa,pb,sites,charges,nnuc,pair,packed(start:))
         else
            call primitive_pair(a,b,left%exponents(i),right%exponents(j),pa,pb,sites,charges,nnuc,pair)''')
if s.count('call primitive_pair(') != 4 or s.count('if(present(packed))') != 2:
    raise RuntimeError("Unexpected primitive pair layout")
one.write_text(s)
model = src / 'spherical/shell_model.f90'
s = model.read_text()
a=s.index('   subroutine integrals(')
b=s.index('   end subroutine',a)
f=s[a:b]
f=f.replace('      call factor_metric(aux,metric)','''      call pack_attraction(orb,xyz,charges,size(z),offsets,packed,aux,metric)''').replace('      integer :: i,j,k,stat,ii,jj,kk','''      integer :: i,j,k,stat,ii,jj,kk
      integer,allocatable :: offsets(:,:)
      real(dp),allocatable :: packed(:)''').replace('.true.,pair,stat)','.true.,pair,stat, &\n                                       packed=packed(offsets(i,j):))')
s=s[:a]+Path(__file__).with_name('attraction.inc').read_text()+f+s[b:]
if s.count("call pack_attraction(") != 1 or s.count("packed=packed(offsets") != 1:
    raise RuntimeError("Unexpected shell model layout")
model.write_text(s)

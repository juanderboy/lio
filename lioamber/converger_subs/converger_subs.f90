#include "../datatypes/datatypes.fh"
module converger_subs
   use gpu_interface
   use linalg_interface
   use packed_storage_interface

   implicit none
   LIODBLE, private :: ad_delta = 0.0d0
   integer, private :: ad_depth = 0
contains
   integer function scf_diis_depth(iter) result(depth)
      use converger_data, only: ndiis, scf_curr_was_diis
      integer, intent(in) :: iter
      depth = 0
      if (.not.scf_curr_was_diis) return
      depth = min(iter,ndiis)
      if (ad_delta > 0.d0) depth = ad_depth
   end function
#  include "converger_commons.f90"
#  include "converger_diis.f90"
#  include "converger_ediis.f90"
#  include "converger_ls.f90"

end module converger_subs

!
! Copyright (C) 2004 Vanderbilt's group at Rutgers University, NJ
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
SUBROUTINE kp_strings( nppstr, gdir, nsym, time_reversal, s, t_rev, ft, bg, npk, &
                        k1,k2,k3, nk1,nk2,nk3, nks, xk, wk )
   !! * Generate a k-point grid in the two dimensions other than gdir;
   !! * generate a string of k-points for every k-point in the 2D grid.
   !
   USE kinds, ONLY: DP
   !
   IMPLICIT NONE
   !
!  --- Input arguments ---
   INTEGER , INTENT(IN) :: k1
   INTEGER , INTENT(IN) :: k2
   INTEGER , INTENT(IN) :: k3
   INTEGER , INTENT(IN) :: nk1
   INTEGER , INTENT(IN) :: nk2
   INTEGER , INTENT(IN) :: nk3
   INTEGER , INTENT(IN) :: nppstr
   INTEGER , INTENT(IN) :: npk
   INTEGER , INTENT(IN) :: nsym
   INTEGER , INTENT(IN) :: gdir
   INTEGER , INTENT(IN) :: s(3,3,48)
   INTEGER , INTENT(IN) :: t_rev(48)
   REAL(DP), INTENT(IN) :: ft(3,48)
   LOGICAL , INTENT(IN) :: time_reversal
   REAL(DP) , INTENT(IN) :: bg(3,3)

!  --- Output arguments ---
   INTEGER , INTENT(OUT) :: nks
   REAL(DP), INTENT(OUT) :: xk(3,npk)
   REAL(DP), INTENT(OUT) :: wk(npk)

!  --- Internal definitions ---
   INTEGER :: ipar
   INTEGER :: iort
   INTEGER :: kindex
   INTEGER :: isym, nrot, nk(3), idir(3), s_berry(3,3,48)
   INTEGER :: t_rev_berry(48) = 0
   LOGICAL :: skip_equivalence=.FALSE.
   REAL(DP), PARAMETER :: eps=1.0d-5
   REAL(DP) :: dk(3)
   REAL(DP) :: xk0(3,npk)
   REAL(DP) :: wk0(npk)

!  c_phase weights each representative phase by its string multiplicity.
!  Use spatial operations that preserve the direction and phase of the loop.
   idir(:) = 0
   idir(gdir) = 1
   nrot = 0
   s_berry(:,:,:) = 0
   DO isym = 1,nsym
      IF (t_rev(isym) /= 0) CYCLE
      IF (ANY(s(:,gdir,isym) /= idir(:))) CYCLE
      ! A translation along the string can change its electronic phase.
      IF (ABS(ft(gdir,isym)-NINT(ft(gdir,isym))) > eps) CYCLE
      nrot = nrot+1
      s_berry(:,:,nrot) = s(:,:,isym)
   END DO

!  --- Generate a k-point grid in the two dimensions other than gdir ---
   nk(:) = (/ nk1, nk2, nk3 /)
   nk(gdir) = 1
   CALL kpoint_grid (nrot, time_reversal, skip_equivalence, s_berry, t_rev_berry, bg, &
                     npk, k1,k2,k3, nk(1),nk(2),nk(3), nks, xk0, wk0 )

!  --- Generate a string of k-points for every k-point in the 2D grid ---
   kindex = 0
   dk(1) = bg(1,gdir) / REAL(nppstr-1,DP)
   dk(2) = bg(2,gdir) / REAL(nppstr-1,DP)
   dk(3) = bg(3,gdir) / REAL(nppstr-1,DP)
   DO iort = 1,nks
      DO ipar = 1, nppstr
         kindex = kindex+1
         xk(1,kindex) = xk0(1,iort) + REAL(ipar-1,DP)*dk(1)
         xk(2,kindex) = xk0(2,iort) + REAL(ipar-1,DP)*dk(2)
         xk(3,kindex) = xk0(3,iort) + REAL(ipar-1,DP)*dk(3)
         wk(kindex) = wk0(iort) / REAL(nppstr,DP)
      END DO
   END DO
   nks=nks*nppstr

END SUBROUTINE kp_strings

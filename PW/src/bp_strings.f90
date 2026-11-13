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
   INTEGER :: isym, i, j, nrot, nk(3), idir(3), s_berry(3,3,48)
   INTEGER :: t_rev_berry(48) = 0
   LOGICAL :: compatible
   LOGICAL :: skip_equivalence=.FALSE.
   REAL(DP), PARAMETER :: eps=1.0d-5
   REAL(DP) :: shift(3), rotated_shift(3)
   REAL(DP) :: dk(3)
   REAL(DP) :: xk0(3,npk)
   REAL(DP) :: wk0(npk)

!  --- Select crystal symmetries that preserve the oriented strings ---
   IF (gdir < 1 .OR. gdir > 3) CALL errore('kp_strings','gdir different from 1, 2, or 3',1)
   idir(:) = 0
   idir(gdir) = 1
   nk(:) = (/ nk1, nk2, nk3 /)
   nk(gdir) = 1
   shift(:) = 0.5_dp * REAL((/ k1, k2, k3 /),DP) / REAL(nk,DP)
   nrot = 0
   s_berry(:,:,:) = 0
   DO isym = 1,nsym
      IF (t_rev(isym) /= 0) CYCLE
      IF (ANY(s(:,gdir,isym) /= idir(:))) CYCLE
      ! A translation along the string can change its electronic phase.
      IF (ABS(ft(gdir,isym)-NINT(ft(gdir,isym))) > eps) CYCLE
      ! Require the whole transverse grid, including its shift, to map onto itself.
      compatible = .TRUE.
      DO j = 1,3
         DO i = 1,3
            IF (MOD(s(i,j,isym)*nk(i),nk(j)) /= 0) compatible = .FALSE.
         END DO
      END DO
      rotated_shift(:) = (MATMUL(s(:,:,isym),shift)-shift) * REAL(nk,DP)
      IF (ANY(ABS(rotated_shift-NINT(rotated_shift)) > eps)) compatible = .FALSE.
      IF (.NOT. compatible) CYCLE
      nrot = nrot+1
      s_berry(:,:,nrot) = s(:,:,isym)
   END DO

!  --- Generate a k-point grid in the two dimensions other than gdir ---
   IF (gdir == 1) THEN
      CALL kpoint_grid (nrot, time_reversal, skip_equivalence, s_berry, t_rev_berry, bg, &
                        npk, k1,k2,k3, 1,nk2,nk3, nks, xk0, wk0 ) 
   ELSE IF (gdir == 2) THEN
      CALL kpoint_grid (nrot, time_reversal, skip_equivalence, s_berry, t_rev_berry, bg, &
                        npk, k1,k2,k3, nk1,1,nk3, nks, xk0, wk0 ) 
   ELSE IF (gdir == 3) THEN
      CALL kpoint_grid (nrot, time_reversal, skip_equivalence, s_berry, t_rev_berry, bg, &
                        npk, k1,k2,k3, nk1,nk2,1, nks, xk0, wk0 ) 
   END IF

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

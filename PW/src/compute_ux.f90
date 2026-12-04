!
! Copyright (C) 2007-2012 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
   SUBROUTINE compute_ux( m_loc,ux,nat )
   !
   !! This subroutine determines the direction of a fixed quantization axis
   !! from the starting magnetization.
   !
   USE kinds,            ONLY : DP
   USE constants,        ONLY : pi, eps12
   USE io_global,        ONLY : stdout
   USE noncollin_module, ONLY : lsign, ux_computed
   !
   IMPLICIT NONE
   !
   INTEGER,  INTENT(IN)  :: nat
   !! number of atoms
   REAL(DP), INTENT(OUT) :: ux(3)
   !! fixed direction to calculate signs
   REAL(DP), INTENT(IN)  :: m_loc(3,nat)
   !! local moments
   !
   ! ... local variables
   !
   REAL(DP) :: amag, uxmod ! modulus of the magnetization and of ux 
   !
   INTEGER :: na          ! counter on atoms
   INTEGER :: starting_na ! auxiliary variable
   LOGICAL :: is_parallel ! external function true if two vectors are parallel
   !
   !  Do not use the sign feature in the general case
   !
   lsign=.FALSE.
   ux=0.0_DP
   !
   starting_na=0
   DO na=1,nat
      amag=m_loc(1,na)**2+m_loc(2,na)**2+m_loc(3,na)**2
      IF (amag > eps12) THEN
         ux(:)=m_loc(:,na)
         starting_na=na
         lsign=.TRUE.
         GOTO 20
      ENDIF
   ENDDO
20 CONTINUE
   !
   !  The sign feature is used only when all initial magnetizations are parallel
   !  to a fixed direction that is taken as the quantization axis.
   !
   DO na=starting_na+1, nat
      lsign=lsign.AND.is_parallel(ux,m_loc(:,na))
   ENDDO
   !
   IF (lsign) THEN
      uxmod=ux(1)**2+ux(2)**2+ux(3)**2
      IF (uxmod<eps12) CALL errore( 'compute_ux','strange uxmod', 1 )
      ux=ux/SQRT(uxmod)
      WRITE( stdout,'(/,5x,"Fixed quantization axis for GGA: ", 3f12.6)' ) &
                          ux(1), ux(2), ux(3)
   ENDIF
   !
   ux_computed = .TRUE.
   !
   RETURN
   !
   END SUBROUTINE compute_ux
   !
   !-----------------------------------------------------------------------
   SUBROUTINE set_m_loc_and_ux_nc( )
   !-----------------------------------------------------------------------
   !
   !! Noncollinear case: sets the starting local moments m_loc from
   !! starting_magnetization, angle1 and angle2, and from them the fixed
   !! quantization axis (ux, lsign) that compute_rho uses for the GGA.
   !! Called by setup and by post_xml_init: codes that start from read_file
   !! (ph.x, hp.x, ...) compute the potential without going through setup.
   !! clean_pw(.FALSE.) keeps m_loc, ux and lsign, so the band structure
   !! runs of ph.x and hp.x use the same axis.
   !
   USE kinds,            ONLY : DP
   USE ions_base,        ONLY : nat, ityp
   USE lsda_mod,         ONLY : starting_magnetization
   USE noncollin_module, ONLY : m_loc, angle1, angle2, ux
   USE xc_lib,           ONLY : xclib_dft_is
   !
   IMPLICIT NONE
   !
   INTEGER :: na
   !
   IF ( .NOT. ALLOCATED(m_loc) ) ALLOCATE( m_loc(3,nat) )
   DO na = 1, nat
      m_loc(1,na) = starting_magnetization(ityp(na)) * &
                    SIN( angle1(ityp(na)) ) * COS( angle2(ityp(na)) )
      m_loc(2,na) = starting_magnetization(ityp(na)) * &
                    SIN( angle1(ityp(na)) ) * SIN( angle2(ityp(na)) )
      m_loc(3,na) = starting_magnetization(ityp(na)) * &
                    COS( angle1(ityp(na)) )
   END DO
   !
   ux = 0.0_DP
   IF ( xclib_dft_is('gradient') ) CALL compute_ux( m_loc, ux, nat )
   !
   END SUBROUTINE set_m_loc_and_ux_nc

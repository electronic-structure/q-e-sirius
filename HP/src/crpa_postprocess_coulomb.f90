!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!
!------------------------------------------------------------
SUBROUTINE crpa_postprocess_coulomb(iq)
!------------------------------------------------------------
   !
   ! Postprocess and write Coulomb matrix of the current q to file.
   !
   USE kinds,         ONLY : DP
   USE io_global,     ONLY : ionode, stdout
   USE qpoint,        ONLY : nksq, nksqtot
   USE lsda_mod,      ONLY : nspin
   USE io_files,      ONLY : prefix, tmp_dir
   USE crpacom,       ONLY : v_coul_bare, v_coul_scrd
   USE crpa_pert,     ONLY : pert_basis
   !
   IMPLICIT NONE
   !
   INTEGER, INTENT(IN) :: iq
   ! index of the q point
   !
   CHARACTER(LEN=256) :: filename
   !! Filename to write the U matrix
   INTEGER :: iun
   !! Unit number to write to
   INTEGER :: ios
   !! I/O status
   CHARACTER(LEN=6) :: int_to_char
   !
   CALL start_clock('crpa_postproc')
   !
   IF (ionode) THEN
      !
      WRITE(stdout, '(/5x, a)') "Writing Coulomb matrix elements to file"
      !
      filename = TRIM(prefix) // '.Ucrpa_bare.q' // TRIM(int_to_char(iq)) // '.dat'
      OPEN (NEWUNIT = iun, FILE = TRIM(filename), ERR = 100, IOSTAT = ios)
      CALL write_coulomb(iun, v_coul_bare)
      CLOSE(iun, STATUS = "keep")
      !
      filename = TRIM(prefix) // '.Ucrpa_scrd.q' // TRIM(int_to_char(iq)) // '.dat'
      OPEN (NEWUNIT = iun, FILE = TRIM(filename), ERR = 100, IOSTAT = ios)
      CALL write_coulomb(iun, v_coul_scrd)
      CLOSE(iun, STATUS = "keep")
      !
      ! QE-SIRIUS CI output (ci-tests/Si_cRPA): all Wannier matrix elements of
      ! this q, bare and screened, compared with crpa_iq<N>.ref.yml
      !
      IF (pert_basis == 'wannier') THEN
         filename = "crpa_iq" // TRIM(int_to_char(iq)) // ".yml"
         OPEN (NEWUNIT = iun, FILE = TRIM(filename), ERR = 100, IOSTAT = ios)
         CALL write_yml(iun, v_coul_bare, v_coul_scrd)
         CLOSE(iun, STATUS = "keep")
      ENDIF
      !
      WRITE(stdout, '(5x, a/)') "Done writing Coulomb matrix elements to file"
      !
      ! Print a compact, gauge-robust summary of the interaction to stdout
      ! (for regression testing). Wannier: the full on-site (R=0) density-
      ! density matrix V_iijj (gauge-fixed by projection-only Wannier).
      ! Bands: the pair-diagonal trace (cRPA-U-TRACE), which is gauge invariant.
      !
      IF (pert_basis == 'bands') THEN
         CALL print_interaction_bands(iq)
      ELSEIF (pert_basis == 'wannier') THEN
         CALL print_interaction_wannier(iq)
      ENDIF
      !
   ENDIF
   !
   CALL stop_clock('crpa_postproc')
   !
   RETURN
100  CALL errore('crpa_postprocess_coulomb', 'opening file' // TRIM(filename), ABS(ios))
   !
CONTAINS
!
SUBROUTINE write_coulomb(iun, v)
   !
   USE crpa_pert,     ONLY : npert_tot, nmels_tot
   USE crpa_pert,     ONLY : pert_basis
   !
   IMPLICIT NONE
   !
   INTEGER, INTENT(IN) :: iun
   !! Unit number to write to
   COMPLEX(DP), INTENT(IN) :: v(nmels_tot, npert_tot)
   !
   IF (pert_basis == 'bands') THEN
      CALL write_coulomb_bands(iun, v)
   ELSEIF (pert_basis == 'wannier') THEN
      CALL write_coulomb_wannier(iun, v)
   ENDIF
   !
END SUBROUTINE write_coulomb
!
SUBROUTINE write_coulomb_bands(iun, v)
   !
   USE constants,     ONLY : RYTOEV
   USE crpa_pert,     ONLY : npert_tot, nmels_tot, pert_nbnd
   !
   IMPLICIT NONE
   !
   INTEGER, INTENT(IN) :: iun
   !! Unit number to write to
   COMPLEX(DP), INTENT(IN) :: v(nmels_tot, npert_tot)
   !
   INTEGER :: ib1, ib2, jb1, jb2, ik1, ik2, ipert1, ipert2
   !
   WRITE(iun, '(a)') "# ib1 jb1 ik1 ib2 jb2 ik2      Re V (eV)      Im V (eV)"
   !
   DO ipert2 = 1, npert_tot
      !
      ib2 = MOD(ipert2 - 1, pert_nbnd) + 1
      jb2 = MOD((ipert2 - 1) / pert_nbnd, pert_nbnd) + 1
      ik2 = (ipert2 - 1) / (pert_nbnd * pert_nbnd) + 1
      !
      DO ipert1 = 1, npert_tot
         !
         ib1 = MOD(ipert1 - 1, pert_nbnd) + 1
         jb1 = MOD((ipert1 - 1) / pert_nbnd, pert_nbnd) + 1
         ik1 = (ipert1 - 1) / (pert_nbnd * pert_nbnd) + 1
         !
         WRITE(iun, '(6I4, 2F20.12)') ib1, jb1, ik1, ib2, jb2, ik2, v(ipert1, ipert2) * RYTOEV
      ENDDO
   ENDDO
   !
END SUBROUTINE write_coulomb_bands
!
SUBROUTINE write_coulomb_wannier(iun, v)
   !
   USE constants,     ONLY : RYTOEV
   USE crpa_pert,     ONLY : npert_tot, pert_iwlist, pert_jwlist, pert_Rlist, &
                             nmels_tot, mels_iwlist, mels_jwlist, mels_Rlist
   !
   IMPLICIT NONE
   !
   INTEGER, INTENT(IN) :: iun
   !! Unit number to write to
   COMPLEX(DP), INTENT(IN) :: v(nmels_tot, npert_tot)
   !
   INTEGER :: iw1, iw2, jw1, jw2, R1(3), R2(3), ipert1, ipert2
   !
   WRITE(iun, '(a)') "# iw1 jw1 R1a R1b R1c iw2 jw2 R2a R2b R2c      Re V (eV)      Im V (eV)"
   !
   DO ipert2 = 1, npert_tot
      !
      iw2 = pert_iwlist(ipert2)
      jw2 = pert_jwlist(ipert2)
      R2  = pert_Rlist(:, ipert2)
      !
      DO ipert1 = 1, nmels_tot
         !
         iw1 = mels_iwlist(ipert1)
         jw1 = mels_jwlist(ipert1)
         R1  = mels_Rlist(:, ipert1)
         !
         WRITE(iun, '(10I4, 2F20.12)') iw1, jw1, R1, iw2, jw2, R2, v(ipert1, ipert2) * RYTOEV
      ENDDO
   ENDDO
   !
END SUBROUTINE write_coulomb_wannier
!
SUBROUTINE write_yml(iun, v, u)
   !
   USE constants,     ONLY : RYTOEV
   USE crpa_pert,     ONLY : npert_tot, pert_iwlist, pert_jwlist, pert_Rlist, &
                             nmels_tot, mels_iwlist, mels_jwlist, mels_Rlist
   !
   IMPLICIT NONE
   !
   INTEGER, INTENT(IN) :: iun
   !! Unit number to write to
   COMPLEX(DP), INTENT(IN) :: v(nmels_tot, npert_tot), u(nmels_tot, npert_tot)
   !! bare and screened Coulomb matrix
   !
   INTEGER :: iw1, iw2, jw1, jw2, R1(3), R2(3), ipert1, ipert2
   !
   DO ipert2 = 1, npert_tot
      !
      iw2 = pert_iwlist(ipert2)
      jw2 = pert_jwlist(ipert2)
      R2  = pert_Rlist(:, ipert2)
      !
      DO ipert1 = 1, nmels_tot
         !
         iw1 = mels_iwlist(ipert1)
         jw1 = mels_jwlist(ipert1)
         R1  = mels_Rlist(:, ipert1)
         !
         WRITE(iun, '("iw1",1I4,"  jw1",1I4,"  R1",3I4,"  iw2",1I4,"  jw2",1I4,"  R2",3I4," :")') &
            iw1, jw1, R1, iw2, jw2, R2
         WRITE(iun, '(2X,"bare:",F12.6,2X,F12.6)') v(ipert1, ipert2) * RYTOEV
         WRITE(iun, '(2X,"screened:",F12.6,2X,F12.6)') u(ipert1, ipert2) * RYTOEV
      ENDDO
   ENDDO
   !
END SUBROUTINE write_yml
!
SUBROUTINE print_interaction_bands(iq)
   !
   ! Pair-diagonal trace T = (1/(Nk N^2)) sum_k sum_ij V_(ij,k),(ij,k) with
   ! rho_(ij,k) = psi_(i,k+q) psi_(j,k)^*. This trace is invariant under a
   ! gauge transformation psi_k -> psi_k U(k). Individual elements, and
   ! sum_ij V_(ii,k),(jj,k) at q /= 0, are not. Useful for testing where we
   ! need gauge invariant quantities to compare with reference numbers.
   !
   USE constants,     ONLY : RYTOEV
   USE crpa_pert,     ONLY : npert_tot
   !
   IMPLICIT NONE
   !
   INTEGER, INTENT(IN) :: iq
   !! index of the q point
   INTEGER :: ip
   COMPLEX(DP) :: v_trace_bare, v_trace_scrd
   !
   v_trace_bare = (0.0_DP, 0.0_DP)
   v_trace_scrd = (0.0_DP, 0.0_DP)
   DO ip = 1, npert_tot
      v_trace_bare = v_trace_bare + v_coul_bare(ip, ip)
      v_trace_scrd = v_trace_scrd + v_coul_scrd(ip, ip)
   ENDDO
   v_trace_bare = v_trace_bare / npert_tot * RYTOEV
   v_trace_scrd = v_trace_scrd / npert_tot * RYTOEV
   !
   WRITE(stdout, '(5x, "cRPA-U-TRACE q=", I4, "  bare=", F16.9, "  scrd=", F16.9, &
      &"  bare_im=", F16.9, "  scrd_im=", F16.9)') iq, REAL(v_trace_bare, KIND = DP), &
      REAL(v_trace_scrd, KIND = DP), AIMAG(v_trace_bare), AIMAG(v_trace_scrd)
   !
END SUBROUTINE print_interaction_bands
!
SUBROUTINE print_interaction_wannier(iq)
   !
   ! Full on-site (R=0) density-density interaction matrix
   ! V_iijj = < w_i0 w_i0 | V | w_j0 w_j0 >, bare and screened. With
   ! projection-only Wannier functions the gauge is fixed, so every element
   ! is reproducible and can be checked directly.
   !
   USE constants,     ONLY : RYTOEV
   USE crpa_pert,     ONLY : npert_tot, nmels_tot, pert_iwlist, pert_jwlist, &
                             pert_Rlist, mels_iwlist, mels_jwlist, mels_Rlist
   !
   IMPLICIT NONE
   !
   INTEGER, INTENT(IN) :: iq
   !! index of the q point
   INTEGER :: ip1, ip2
   !
   WRITE(stdout, '(5x, a, I4)') "cRPA on-site density-density interaction V_iijj (eV) at q=", iq
   !
   DO ip2 = 1, npert_tot
      IF (pert_iwlist(ip2) /= pert_jwlist(ip2)) CYCLE
      IF (ANY(pert_Rlist(:, ip2) /= 0)) CYCLE
      DO ip1 = 1, nmels_tot
         IF (mels_iwlist(ip1) /= mels_jwlist(ip1)) CYCLE
         IF (ANY(mels_Rlist(:, ip1) /= 0)) CYCLE
         WRITE(stdout, '(5x, "cRPA-V-IIJJ q=", I4, "  i=", I4, "  j=", I4, "  bare=", F16.9, "  scrd=", F16.9, &
            &"  bare_im=", F16.9, "  scrd_im=", F16.9)') &
            iq, mels_iwlist(ip1), pert_iwlist(ip2), &
            REAL(v_coul_bare(ip1, ip2), KIND = DP) * RYTOEV, &
            REAL(v_coul_scrd(ip1, ip2), KIND = DP) * RYTOEV, &
            AIMAG(v_coul_bare(ip1, ip2)) * RYTOEV, &
            AIMAG(v_coul_scrd(ip1, ip2)) * RYTOEV
      ENDDO
   ENDDO
   !
END SUBROUTINE print_interaction_wannier
  !
END SUBROUTINE crpa_postprocess_coulomb

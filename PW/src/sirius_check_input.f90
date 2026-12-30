!
! Copyright (C) 2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
MODULE sirius_check_input
  !--------------------------------------------------------------------------
  !! Reject input options which are not supported when the ground state is
  !! computed by SIRIUS. Without these checks most of them are ignored silently.
  !! This module must not depend on mod_sirius, which uses sirius_xc_names.
  !
  IMPLICIT NONE
  !
  PRIVATE
  PUBLIC :: check_sirius_input, check_sirius_driver, sirius_xc_names, &
            check_sirius_response, check_sirius_nscf, check_sirius_solver
  !
  INTEGER :: nerr = 0
  !! number of unsupported options found
  !
CONTAINS
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_sirius_input()
    !------------------------------------------------------------------------
    !! Called at the end of iosys, when pseudopotentials, XC functional and all
    !! cards are known. Reports all unsupported options, then stops.
    !
    USE input_parameters, ONLY : use_sirius_scf, use_sirius_nlcg
    !
    IMPLICIT NONE
    !
#if defined(__SIRIUS)
    IF ( .NOT. ( use_sirius_scf .OR. use_sirius_nlcg ) ) RETURN
    !
    nerr = 0
    CALL check_occupations()
    CALL check_potential()
    CALL check_dispersion()
    CALL check_xc()
    CALL check_hubbard()
    CALL check_ignored()
    !
    IF ( nerr > 0 ) CALL errore( 'check_sirius_input', 'input options not '// &
         'supported by SIRIUS (listed in the output); remove them or run '// &
         'with -use_qe_scf', nerr )
#endif
    !
  END SUBROUTINE check_sirius_input
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_sirius_driver( driver )
    !------------------------------------------------------------------------
    !! For drivers which call electrons() without setting up SIRIUS.
    !
    USE input_parameters, ONLY : use_sirius_scf, use_sirius_nlcg
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: driver
    !
#if defined(__SIRIUS)
    IF ( use_sirius_scf .OR. use_sirius_nlcg ) &
       CALL errore( 'check_sirius_driver', TRIM(driver) // &
                    ' does not support SIRIUS, run with -use_qe_scf', 1 )
#endif
    !
  END SUBROUTINE check_sirius_driver
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_sirius_response( driver )
    !------------------------------------------------------------------------
    !! For linear-response programs, after read_file. They always use the linear
    !! solver of SIRIUS, also with -use_qe_scf, and SIRIUS computes its own
    !! potential from the density. Uses only variables restored by read_file.
    !
    USE noncollin_module,  ONLY : noncolin, i_cons
    USE extfield,          ONLY : tefield, dipfield, gate
    USE bp,                ONLY : lelfield
    USE martyna_tuckerman, ONLY : do_comp_mt
    USE rism3d_facade,     ONLY : lrism3d
    USE control_flags,     ONLY : ts_vdw, mbd_vdw
#if defined(__ENVIRON)
    USE plugin_flags,      ONLY : use_environ
#endif
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: driver
    CHARACTER(LEN=*), PARAMETER :: nopot = 'missing in the Hamiltonian'
    !
#if defined(__SIRIUS)
    nerr = 0
    CALL unsupported( noncolin,   'noncolin', &
                      'the linear solver handles only one spin component' )
    CALL unsupported( tefield .OR. dipfield, 'tefield/dipfield', nopot )
    CALL unsupported( gate,       'gate', nopot )
    CALL unsupported( lelfield,   'lelfield', nopot )
    CALL unsupported( do_comp_mt, "assume_isolated='martyna-tuckerman'", nopot )
    CALL unsupported( i_cons /= 0, 'constrained_magnetization', nopot )
    CALL unsupported( lrism3d,    'trism', nopot )
    CALL unsupported( ts_vdw .OR. mbd_vdw, "vdw_corr='ts'/'mbd'", nopot )
#if defined(__ENVIRON)
    CALL unsupported( use_environ, 'Environ', nopot )
#endif
    CALL check_xc()
    !
    IF ( nerr > 0 ) CALL errore( 'check_sirius_response', 'pw.x options not '// &
         'supported by SIRIUS in ' // TRIM(driver) // ' (listed in the output); '// &
         'use a build without SIRIUS', nerr )
#endif
    !
  END SUBROUTINE check_sirius_response
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_sirius_nscf( driver )
    !------------------------------------------------------------------------
    !! For linear-response programs, before their nscf step: the ground state
    !! needed by the linear solver is set up in non_scf_ph, if SIRIUS is used there.
    !
    USE input_parameters, ONLY : use_sirius_scf
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: driver
    !
#if defined(__SIRIUS)
    IF ( .NOT. use_sirius_scf ) &
       CALL errore( 'check_sirius_nscf', 'the nscf step of ' // TRIM(driver) // &
                    ' needs SIRIUS, run without -use_qe_scf and -sirius_nlcg', 1 )
#endif
    !
  END SUBROUTINE check_sirius_nscf
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_sirius_solver( driver )
    !------------------------------------------------------------------------
    !! For linear-response programs which call the solver or the augmentation
    !! charge of SIRIUS (LR_Modules), but never set up SIRIUS.
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: driver
    !
#if defined(__SIRIUS)
    CALL errore( 'check_sirius_solver', TRIM(driver) // ' does not work in a '// &
                 'build with SIRIUS, use a build without it', 1 )
#endif
    !
  END SUBROUTINE check_sirius_solver
  !
  !--------------------------------------------------------------------------
  SUBROUTINE unsupported( cond, option, reason )
    !------------------------------------------------------------------------
    USE io_global, ONLY : stdout
    !
    IMPLICIT NONE
    !
    LOGICAL, INTENT(IN) :: cond
    CHARACTER(LEN=*), INTENT(IN) :: option, reason
    !
    IF ( .NOT. cond ) RETURN
    nerr = nerr + 1
    WRITE( stdout, '(5X,"SIRIUS: unsupported option ",A,": ",A)' ) &
         TRIM(option), TRIM(reason)
    !
  END SUBROUTINE unsupported
  !
  !--------------------------------------------------------------------------
  SUBROUTINE ignored( cond, option )
    !------------------------------------------------------------------------
    IMPLICIT NONE
    !
    LOGICAL, INTENT(IN) :: cond
    CHARACTER(LEN=*), INTENT(IN) :: option
    !
    IF ( cond ) CALL infomsg( 'check_sirius_input', &
                              TRIM(option) // ' is ignored by SIRIUS' )
    !
  END SUBROUTINE ignored
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_occupations()
    !------------------------------------------------------------------------
    !! In nscf and bands calculations the occupations are computed by QE.
    !
    USE kinds,            ONLY : DP
    USE control_flags,    ONLY : lscf
    USE klist,            ONLY : lgauss, ltetra, two_fermi_energies, tot_charge
    USE fixed_occ,        ONLY : tfixed_occ
    USE lsda_mod,         ONLY : nspin
    USE ions_base,        ONLY : nat, ityp, zv
    USE input_parameters, ONLY : nbnd, twochem, dmft, lgcscf, lfcp
    !
    IMPLICIT NONE
    !
    REAL(DP) :: nelec, maxocc
    LOGICAL  :: empty_bands
    !
    IF ( .NOT. lscf ) RETURN
    !
    CALL unsupported( ABS(tot_charge) > 1.D-10, 'tot_charge', &
                      'the cell would be computed as neutral' )
    CALL unsupported( two_fermi_energies, 'tot_magnetization', &
                      'the total magnetization cannot be constrained' )
    CALL unsupported( ltetra, "occupations='tetrahedra*'", 'only smearing is implemented' )
    ! also covers one_atom_occupations, which requires 'from_input'
    CALL unsupported( tfixed_occ, "occupations='from_input'", 'only smearing is implemented' )
    !
    IF ( .NOT. ( lgauss .OR. ltetra .OR. tfixed_occ ) ) THEN
       ! SIRIUS needs a smearing width, unless all bands are full
       nelec = SUM( zv(ityp(1:nat)) ) - tot_charge
       maxocc = 2.0_DP
       IF ( nspin == 4 ) maxocc = 1.0_DP
       empty_bands = nbnd * maxocc > nelec + 1.D-8
       CALL unsupported( nspin == 2 .OR. empty_bands, "occupations='fixed'", &
            'not available with nspin=2 or empty bands, use a small smearing' )
    ENDIF
    !
    CALL unsupported( twochem, 'twochem', 'only one chemical potential is available' )
    CALL unsupported( dmft,    'dmft',    'not implemented' )
    CALL unsupported( lgcscf,  'lgcscf',  'not implemented' )
    CALL unsupported( lfcp,    'lfcp',    'not implemented' )
    !
  END SUBROUTINE check_occupations
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_potential()
    !------------------------------------------------------------------------
    !! Terms of the Hamiltonian and of the energy which SIRIUS does not know.
    !
    USE control_flags,     ONLY : lscf, lforce => tprnfor, tstress, sic, scissor, &
                                  textfor, do_makov_payne
    USE extfield,          ONLY : tefield, dipfield, gate
    USE bp,                ONLY : lelfield
    USE martyna_tuckerman, ONLY : do_comp_mt
    USE esm,               ONLY : do_comp_esm
    USE Coul_cut_2D,       ONLY : do_cutoff_2D
    USE noncollin_module,  ONLY : i_cons
    USE gvecw,             ONLY : qcutz
    USE qmmm,              ONLY : qmmm_mode
    USE input_parameters,  ONLY : trism
#if defined(__ENVIRON)
    USE plugin_flags,      ONLY : use_environ
#endif
#if defined(__OSCDFT)
    USE plugin_flags,      ONLY : use_oscdft
#endif
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), PARAMETER :: nopot = 'missing in the Hamiltonian'
    !
    CALL unsupported( tefield .OR. dipfield, 'tefield/dipfield', nopot )
    CALL unsupported( gate,       'gate', nopot )
    CALL unsupported( lelfield,   'lelfield', nopot )
    CALL unsupported( do_comp_mt, "assume_isolated='martyna-tuckerman'", nopot )
    CALL unsupported( do_makov_payne .AND. lscf, "assume_isolated='makov-payne'", &
                      'the correction would not be added to the energy' )
    CALL unsupported( ( do_comp_esm .OR. do_cutoff_2D ) .AND. ( lforce .OR. tstress ), &
                      "assume_isolated='esm'/'2D'", 'forces and stress are not implemented' )
    ! i_cons=4: external B_field
    CALL unsupported( i_cons /= 0, 'constrained_magnetization/B_field', nopot )
    CALL unsupported( trism,      'trism', nopot )
    CALL unsupported( sic,        'sic_gamma', nopot )
    CALL unsupported( scissor,    'sci_vb/sci_cb', nopot )
    CALL unsupported( qcutz > 0.D0, 'qcutz', 'modified kinetic energy is not implemented' )
    CALL unsupported( qmmm_mode == 2, 'tqmmm', 'electrostatic coupling is not implemented' )
    CALL unsupported( textfor .AND. lforce, 'ATOMIC_FORCES', &
                      'the energy of the external forces would be missing' )
#if defined(__ENVIRON)
    CALL unsupported( use_environ, 'Environ', nopot )
#endif
#if defined(__OSCDFT)
    CALL unsupported( use_oscdft,  'OSCDFT', nopot )
#endif
    !
  END SUBROUTINE check_potential
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_dispersion()
    !------------------------------------------------------------------------
    USE control_flags, ONLY : lscf, llondon, ldftd3, lxdm, ts_vdw, mbd_vdw
    !
    IMPLICIT NONE
    !
    CALL unsupported( ldftd3 .AND. lscf, "vdw_corr='grimme-d3'", &
                      'missing in the total energy and in the stress' )
    CALL unsupported( llondon .AND. lscf, "vdw_corr='grimme-d2'", 'not implemented' )
    CALL unsupported( lxdm .AND. lscf, "vdw_corr='xdm'", 'not implemented' )
    ! these two contribute to the potential
    CALL unsupported( ts_vdw .OR. mbd_vdw, "vdw_corr='ts'/'mbd'", 'not implemented' )
    !
  END SUBROUTINE check_dispersion
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_xc()
    !------------------------------------------------------------------------
    USE funct, ONLY : get_dft_name
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=32) :: exch, corr
    LOGICAL :: ok
    !
    CALL sirius_xc_names( exch, corr, ok )
    CALL unsupported( .NOT. ok, 'XC functional ' // TRIM(get_dft_name()), &
                      'only LDA (PZ, PW), PBE, PBEsol and PW91 are available' )
    !
  END SUBROUTINE check_xc
  !
  !--------------------------------------------------------------------------
  SUBROUTINE sirius_xc_names( exch, corr, ok )
    !------------------------------------------------------------------------
    !! Translate the XC functional of QE to the libxc names used by SIRIUS.
    !! An empty name means that there is no such term.
    !
    USE xc_lib, ONLY : xclib_get_id, xclib_dft_is, xclib_dft_is_libxc
    USE funct,  ONLY : dft_is_nonlocc
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(OUT) :: exch, corr
    LOGICAL, INTENT(OUT) :: ok
    !! false if the functional is not available
    !
    INTEGER :: iexch, icorr, igcx, igcc
    !
    exch = ' '
    corr = ' '
    ok = .NOT. ( xclib_dft_is('meta') .OR. xclib_dft_is('hybrid') .OR. dft_is_nonlocc() )
    ok = ok .AND. xclib_get_id('MGGA','EXCH') == 0 .AND. xclib_get_id('MGGA','CORR') == 0
    IF ( .NOT. ok ) RETURN
    !
    iexch = xclib_get_id( 'LDA', 'EXCH' )
    icorr = xclib_get_id( 'LDA', 'CORR' )
    igcx  = xclib_get_id( 'GGA', 'EXCH' )
    igcc  = xclib_get_id( 'GGA', 'CORR' )
    !
    ! ... exchange; internal GGA terms are corrections to Slater exchange (1)
    !
    SELECT CASE( igcx )
    CASE( 0 )
       IF ( iexch == 1 ) THEN
          exch = 'XC_LDA_X'
       ELSEIF ( iexch /= 0 ) THEN
          ok = .FALSE.
       ENDIF
    CASE( 2 )
       exch = 'XC_GGA_X_PW91'
       ok = ok .AND. iexch == 1
    CASE( 3 )
       exch = 'XC_GGA_X_PBE'
       ok = ok .AND. iexch == 1
    CASE( 10 )
       exch = 'XC_GGA_X_PBE_SOL'
       ok = ok .AND. iexch == 1
    CASE( 101 )
       exch = 'XC_GGA_X_PBE'
    CASE( 109 )
       exch = 'XC_GGA_X_PW91'
       ok = ok .AND. iexch == 0
    CASE( 116 )
       exch = 'XC_GGA_X_PBE_SOL'
       ok = ok .AND. iexch == 0
    CASE DEFAULT
       ok = .FALSE.
    END SELECT
    !
    ! ... correlation; internal GGA terms are corrections to PW (4)
    !
    SELECT CASE( igcc )
    CASE( 0 )
       IF ( icorr /= 0 .AND. xclib_dft_is_libxc( 'LDA', 'CORR' ) ) THEN
          ! libxc uses the indices 1 and 4 for other functionals
          ok = .FALSE.
       ELSEIF ( icorr == 1 ) THEN
          corr = 'XC_LDA_C_PZ'
       ELSEIF ( icorr == 4 ) THEN
          corr = 'XC_LDA_C_PW'
       ELSEIF ( icorr /= 0 ) THEN
          ok = .FALSE.
       ENDIF
    CASE( 2 )
       corr = 'XC_GGA_C_PW91'
       ok = ok .AND. icorr == 4
    CASE( 4 )
       corr = 'XC_GGA_C_PBE'
       ok = ok .AND. icorr == 4
    CASE( 8 )
       corr = 'XC_GGA_C_PBE_SOL'
       ok = ok .AND. icorr == 4
    CASE( 130 )
       corr = 'XC_GGA_C_PBE'
    CASE( 133 )
       corr = 'XC_GGA_C_PBE_SOL'
       ok = ok .AND. icorr == 0
    CASE( 134 )
       corr = 'XC_GGA_C_PW91'
       ok = ok .AND. icorr == 0
    CASE DEFAULT
       ok = .FALSE.
    END SELECT
    !
  END SUBROUTINE sirius_xc_names
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_hubbard()
    !------------------------------------------------------------------------
    USE kinds,            ONLY : DP
    USE control_flags,    ONLY : gamma_only
    USE noncollin_module, ONLY : noncolin
    USE input_parameters, ONLY : ntyp, lda_plus_u, lda_plus_u_kind, Hubbard_projectors, &
                                 Hubbard_U, Hubbard_U2, Hubbard_Um, Hubbard_Um_nc,      &
                                 Hubbard_V, Hubbard_J0, Hubbard_alpha, Hubbard_beta,    &
                                 Hubbard_alpha_back, Hubbard_alpha_m, Hubbard_alpha_m_nc
    !
    IMPLICIT NONE
    !
    REAL(DP), PARAMETER :: eps = 1.D-16
    LOGICAL :: extra(ntyp)
    !! J0, alpha or beta are set for this atom type
    !
    IF ( .NOT. lda_plus_u ) RETURN
    !
    CALL unsupported( noncolin, 'HUBBARD with noncolin', 'not implemented' )
    CALL unsupported( gamma_only, 'HUBBARD with K_POINTS gamma', &
                      'not implemented, use an automatic 1 1 1 grid' )
    CALL unsupported( .NOT. ( Hubbard_projectors == 'atomic' .OR.       &
                              Hubbard_projectors == 'ortho-atomic' .OR. &
                              Hubbard_projectors == 'norm-atomic' ),    &
                      'HUBBARD projectors ' // TRIM(Hubbard_projectors), 'not implemented' )
    CALL unsupported( ANY( ABS(Hubbard_Um) > eps ) .OR. ANY( ABS(Hubbard_Um_nc) > eps ) .OR. &
                      ANY( ABS(Hubbard_alpha_m) > eps ) .OR. ANY( ABS(Hubbard_alpha_m_nc) > eps ), &
                      'orbital-resolved HUBBARD parameters', 'not implemented' )
    CALL unsupported( ANY( ABS(Hubbard_U2(1:ntyp)) > eps ) .OR. &
                      ANY( ABS(Hubbard_alpha_back(1:ntyp)) > eps ) .OR. &
                      ANY( ABS(Hubbard_V(:,:,2:4)) > eps ), &
                      'HUBBARD background channels', 'not implemented' )
    ! U+J is wrong in SIRIUS without the commits of its branch fix/hubbard-j;
    ! remove this check when they are part of the required version
    CALL unsupported( lda_plus_u_kind == 1, 'HUBBARD J', &
                      'the full interaction matrix is not correct' )
    !
    extra(:) = ABS(Hubbard_J0(1:ntyp))    > eps .OR. &
               ABS(Hubbard_alpha(1:ntyp)) > eps .OR. &
               ABS(Hubbard_beta(1:ntyp))  > eps
    CALL unsupported( lda_plus_u_kind == 2 .AND. ANY(extra), &
                      'HUBBARD J0/ALPHA/B with V', 'they would be ignored' )
    CALL unsupported( lda_plus_u_kind == 0 .AND. &
                      ANY( extra .AND. ABS(Hubbard_U(1:ntyp)) <= eps ), &
                      'HUBBARD J0/ALPHA/B without U', 'they would be ignored' )
    !
  END SUBROUTINE check_hubbard
  !
  !--------------------------------------------------------------------------
  SUBROUTINE check_ignored()
    !------------------------------------------------------------------------
    !! Options which only affect the algorithm: warn, but continue.
    !
    USE control_flags,    ONLY : lscf, lmd, restart
    USE input_parameters, ONLY : diagonalization, startingwfc, mixing_mode,       &
                                 mixing_fixed_ns, scf_must_converge, nr1s, nr2s,  &
                                 nr3s, tqr, real_space, tq_smoothing,             &
                                 tbeta_smoothing, pot_extrapolation,              &
                                 wfc_extrapolation, nosym_evc, no_t_rev,          &
                                 use_all_frac, force_symmorphic
    !
    IMPLICIT NONE
    !
    CALL ignored( diagonalization /= 'david' .AND. diagonalization /= 'davidson', &
                  'diagonalization' )
    CALL ignored( MAX( nr1s, nr2s, nr3s ) > 0, 'nr1s/nr2s/nr3s' )
    CALL ignored( tqr, 'tqr' )
    CALL ignored( real_space, 'real_space' )
    CALL ignored( tq_smoothing .OR. tbeta_smoothing, 'tq_smoothing/tbeta_smoothing' )
    CALL ignored( nosym_evc .OR. no_t_rev .OR. use_all_frac .OR. force_symmorphic, &
                  'nosym_evc/no_t_rev/use_all_frac/force_symmorphic' )
    !
    IF ( .NOT. lscf ) RETURN
    !
    CALL ignored( startingwfc /= 'atomic+random' .AND. .NOT. restart, 'startingwfc' )
    CALL ignored( mixing_mode /= 'plain', 'mixing_mode' )
    CALL ignored( mixing_fixed_ns > 0, 'mixing_fixed_ns' )
    CALL ignored( .NOT. scf_must_converge, 'scf_must_converge' )
    CALL ignored( lmd .AND. ( pot_extrapolation /= 'atomic' .OR. &
                              wfc_extrapolation /= 'none' ), &
                  'pot_extrapolation/wfc_extrapolation' )
    !
  END SUBROUTINE check_ignored
  !
END MODULE sirius_check_input

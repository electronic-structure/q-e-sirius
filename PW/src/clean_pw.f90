
! Copyright (C) 2001-2025 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------
SUBROUTINE clean_pw( lflag )
  !----------------------------------------------------------------------
  !! This routine deallocates dynamically allocated arrays.
  !
  !! * If lflag=.TRUE.  all arrays are deallocated; should be called at
  !!   the end of a calculation, or before a completely new calculation
  !! 
  !! * if lflag=.FALSE. all arrays are deallocated, except those allocated
  !!   in initialization routines: iosys, read_file, setup, read_pseudo.
  !!   This is useful when a new calculation has to be performed on the
  !!   same system (e.g. in neb, phonon, vc-relax). Beware: in that case, 
  !!   the above-mentioned routines should NOT be called again.
  !
  !!   FIXME: should be made more granular and able to deallocate
  !!   specific subset of arrays, e.g.: deallocate only arrays that
  !!   - depend upon the number of k-points 
  !!   - depend upon the cutoff
  !!   - depend upon the FFT grid
  !!   - ....
  !
  USE cellmd,               ONLY : lmovecell
  USE ions_base,            ONLY : deallocate_ions_base
  USE fixed_occ,            ONLY : f_inp
  USE ktetra,               ONLY : deallocate_tetra
  USE klist,                ONLY : xk, wk, deallocate_igk
  USE lsda_mod,             ONLY : isk
  USE gvect,                ONLY : deallocate_gvect
  USE vlocal,               ONLY : strf, vloc
  USE wvfct,                ONLY : g2kin, et, wg, btype
  USE force_mod,            ONLY : force
  USE scf,                  ONLY : rho, v, vltot, rho_core, rhog_core, tau_core, taug_core, &
                                   vrs, kedtau, destroy_scf_type, vnew
  USE symm_base,            ONLY : irt
  USE symme,                ONLY : sym_rho_deallocate
  USE wavefunctions,        ONLY : deallocate_wfc, psic, psic_nc
  USE uspp,                 ONLY : deallocate_uspp
  USE uspp_param,           ONLY : upf
  USE atwfc_mod,            ONLY : deallocate_tab_atwfc
  USE beta_mod,             ONLY : deallocate_tab_beta
  USE qrad_mod,             ONLY : deallocate_tab_qrad
  USE vloc_mod,             ONLY : deallocate_tab_vloc
  USE rhoat_mod,            ONLY : deallocate_tab_rhoat
  USE rhoc_mod,             ONLY : deallocate_tab_rhc, deallocate_tab_tac
  USE m_gth,                ONLY : deallocate_gth
  USE ldaU,                 ONLY : deallocate_hubbard, order_um
  USE extfield,             ONLY : forcefield, forcegate
  USE fft_base,             ONLY : dfftp, dffts  
  USE fft_base,             ONLY : pstickdealloc
  USE fft_types,            ONLY : fft_type_deallocate
  USE noncollin_module,     ONLY : deallocate_noncol, m_loc, ux_computed
  USE dynamics_module,      ONLY : deallocate_dyn_vars
  USE paw_init,             ONLY : deallocate_paw_internals
  USE atom,                 ONLY : msh, rgrid
  USE radial_grids,         ONLY : deallocate_radial_grid
  USE wannier_new,          ONLY : use_wannier
  !
  USE london_module,        ONLY : dealloca_london
  USE xdm_module,           ONLY : cleanup_xdm
  USE ctb09,                ONLY : ae_deallocate
  USE constraints_module,   ONLY : deallocate_constraint
  USE realus,               ONLY : deallocate_realsp
  USE pseudo_types,         ONLY : deallocate_pseudo_upf
  USE bp,                   ONLY : deallocate_bp_efield
  USE exx,                  ONLY : deallocate_exx
  USE Coul_cut_2D,          ONLY : deallocate_cutoff_2D
  !
  USE control_flags,        ONLY : ts_vdw, mbd_vdw, use_gpu
  USE tsvdw_module,         ONLY : tsvdw_finalize
  USE libmbd_interface,     ONLY : clean_mbd
  USE dftd3_qe,             ONLY : dftd3_clean
  USE mod_sirius
  !
  USE control_flags,        ONLY : sic, scissor
  USE sic_mod,              ONLY : deallocate_sic
  USE sci_mod,              ONLY : deallocate_scissor
  !
  USE rism_module,          ONLY : deallocate_rism
#if defined (__ENVIRON)
  USE plugin_flags,         ONLY : use_environ
  USE environ_base_module,  ONLY : clean_environ
#endif
#if defined (__OSCDFT)
   USE plugin_flags,     ONLY : use_oscdft
   USE oscdft_base,      ONLY : oscdft_ctx
#endif
  !
  IMPLICIT NONE
  !
  LOGICAL, INTENT(IN) :: lflag
  !! see routine main comments.
  !
  ! ... local variables
  !
  INTEGER :: nt, nr1, nr2, nr3, istat
  !
#if defined(__SIRIUS)
  IF (use_sirius_scf.OR.use_sirius_nlcg) THEN
    CALL clear_sirius
  ENDIF
#endif

  IF ( lflag ) THEN
     !
     !! pseudopotentials, interpolation tables built from the pseudopotential
     ! 
     IF( ALLOCATED( upf ) ) THEN
        DO nt = 1, SIZE( upf )
           CALL deallocate_pseudo_upf( upf( nt ) )
        ENDDO
        DEALLOCATE( upf )
     ENDIF
     !
     CALL deallocate_tab_beta()
     CALL deallocate_tab_qrad()
     CALL deallocate_tab_vloc()
     CALL deallocate_tab_rhoat()
     CALL deallocate_tab_rhc()
     CALL deallocate_tab_tac()
     !
     !! atomic quantities
     ! 
     IF (ALLOCATED(msh)) DEALLOCATE( msh )
     CALL deallocate_radial_grid( rgrid )
     !
     !! atomic positions, forces
     ! 
     CALL deallocate_ions_base()
     !
     IF ( ALLOCATED( force )      ) DEALLOCATE( force      )
     IF ( ALLOCATED( forcefield ) ) DEALLOCATE( forcefield )
     IF ( ALLOCATED( forcegate )  ) DEALLOCATE( forcegate  )
     IF ( ALLOCATED( irt )        ) DEALLOCATE( irt        )
     IF ( ALLOCATED( m_loc )      ) DEALLOCATE( m_loc      )
     ux_computed = .FALSE.
     !
     !! other arrays allocated at the very beginning of the calculation
     !
     CALL dealloca_london()
     CALL cleanup_xdm()
     CALL ae_deallocate()
     CALL dftd3_clean()
     CALL deallocate_constraint()
     CALL deallocate_tetra()
     IF ( ALLOCATED( f_inp ) )  DEALLOCATE( f_inp )
     IF ( ALLOCATED( isk ) )  DEALLOCATE( isk )
     IF ( ALLOCATED( wk ) )   DEALLOCATE( wk )
     IF ( ALLOCATED( xk ) )   DEALLOCATE( xk )
     !
  ENDIF
  !
  CALL deallocate_bp_efield()
  !
  CALL deallocate_hubbard( lflag )
  !
  !! arrays in gvect module
  !
  CALL deallocate_gvect( lmovecell )
  !
  CALL sym_rho_deallocate()
  !
  !! arrays allocated in allocate_fft.f90 ( and never deallocated )
  !
  CALL destroy_scf_type( rho  )
  CALL destroy_scf_type( v    )
  CALL destroy_scf_type( vnew )
  !
  IF ( ALLOCATED( order_um))     DEALLOCATE (order_um) 
  IF ( ALLOCATED( kedtau ) )     DEALLOCATE( kedtau )
  IF ( ALLOCATED( vltot  ) )     DEALLOCATE( vltot  )
  IF ( ALLOCATED( rho_core  ) ) THEN
     !$acc exit data delete(rho_core)
     DEALLOCATE( rho_core  )
  END IF
  IF ( ALLOCATED( rhog_core ) )  DEALLOCATE( rhog_core )
  IF ( ALLOCATED( tau_core  ) ) THEN
     !$acc exit data delete(tau_core)
     DEALLOCATE( tau_core  )
  END IF
  IF ( ALLOCATED( taug_core ) )  DEALLOCATE( taug_core )
  !
  IF ( ALLOCATED( psic    ) )    DEALLOCATE( psic    )
  IF ( ALLOCATED( psic_nc ) )    DEALLOCATE( psic_nc )
  IF ( ALLOCATED( vrs     ) ) THEN
     !$acc exit data delete(vrs)
     DEALLOCATE( vrs     )
  END IF
  !
  !! arrays allocated in allocate_locpot.f90 ( and never deallocated )
  !
  IF ( ALLOCATED( vloc )      )  DEALLOCATE( vloc      )
  IF ( ALLOCATED( strf )      )  DEALLOCATE( strf      )
  CALL deallocate_cutoff_2D ()
  !
  CALL deallocate_tab_atwfc()
  CALL deallocate_uspp() 
  !
  CALL deallocate_gth( lflag ) 
  CALL deallocate_noncol()
  CALL deallocate_igk()
  !
  !! arrays allocated in init_run.f90 ( and never deallocated )
  !
  IF ( ALLOCATED( g2kin ) ) THEN
     !$acc exit data delete(g2kin)
     DEALLOCATE( g2kin )
  END IF
  IF ( ALLOCATED( et ) ) THEN
     !$acc exit data delete(et)
     DEALLOCATE( et )
  END IF
  IF ( ALLOCATED( wg ) )         DEALLOCATE( wg )
  IF ( ALLOCATED( btype ) )      DEALLOCATE( btype )
  !
  !! arrays allocated in allocate_wfc.f90 ( and never deallocated )
  !
  CALL deallocate_wfc ( )
  !
  !! fft structures allocated in data_structure.f90  
  !
  ! UGLY HACK WARNING: unlike previous versions, fft_type_deallocate
  ! removes all information about FFT grids, including FFT dimensions.
  ! If however FFT dimensions were set from input data, one may end
  ! up with a different grid if FFT grids are re-initialized later.
  ! The following workaround restores the previous functionality.
  !
  nr1 = dfftp%nr1; nr2 = dfftp%nr2; nr3 = dfftp%nr3
  CALL fft_type_deallocate( dfftp )
  dfftp%nr1 = nr1; dfftp%nr2 = nr2; dfftp%nr3 = nr3
  !
  nr1 = dffts%nr1; nr2 = dffts%nr2; nr3 = dffts%nr3
  CALL fft_type_deallocate( dffts )
  !
  dffts%nr1 = nr1; dffts%nr2 = nr2; dffts%nr3 = nr3
  !
  !! stick-owner matrix allocated in sticks_base
  !
  CALL pstickdealloc()
  !
  !! arrays allocated for dynamics
  !
  CALL deallocate_dyn_vars()
  !
  !! additional arrays for PAW
  !
  CALL deallocate_paw_internals()
  !
  !! arrays for real-space algorithm
  !
  CALL deallocate_realsp()
  !
  !! for Wannier_ac
  !
  IF (use_wannier) CALL wannier_clean()
  !
  CALL deallocate_exx() 
  !
  IF(sic) CALL deallocate_sic()
  IF(scissor) CALL deallocate_scissor()
  !
  IF (ts_vdw .or. mbd_vdw) CALL tsvdw_finalize()
  IF (mbd_vdw) CALL clean_mbd()
  !
  !! arrays for RISM
  !
  CALL deallocate_rism( lflag )
  !
#if defined (__LEGACY_PLUGINS) 
  CALL plugin_clean( 'PW', lflag )
#endif 
#if defined (__ENVIRON)
  IF (use_environ) CALL clean_environ('PW', lflag)
#endif
#if defined (__OSCDFT)
     IF (use_oscdft .AND. (oscdft_ctx%inp%oscdft_type==2)) THEN
        DEALLOCATE (oscdft_ctx%inp%occupation)
     ENDIF
#endif
  CALL plugin_clean('PW', lflag) 
  !
  RETURN
  !
END SUBROUTINE clean_pw

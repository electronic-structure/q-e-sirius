!
! Copyright (C) 2001-2018 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!----------------------------------------------------------------------------
SUBROUTINE lr_run_nscf( )
  !--------------------------------------------------------------------------
  !
  ! This is the main driver of the PWscf program called from the TDDFPT code.
  ! Inspired by PH/run_nscf.f90
  !
  ! Created by Iurii Timrov (2013)
  !
  USE control_flags,   ONLY : conv_ions, restart
  USE starting_scf,    ONLY : starting_wfc, starting_pot, startingconfig
  USE io_files,        ONLY : prefix, tmp_dir, wfc_dir, seqopn
  USE io_global,       ONLY : stdout
  USE lr_variables,    ONLY : tmp_dir_lr
  USE mp_bands,        ONLY : ntask_groups, intra_bgrp_comm, nyfft
  USE fft_types,       ONLY : fft_type_allocate
  USE fft_base,        ONLY : dffts, dfftp
  USE cell_base,       ONLY : at, bg
  USE gvect,           ONLY : gcutm
  USE gvecs,           ONLY : gcutms
  USE rism_module,     ONLY : lrism, rism_set_restart
  USE lr_variables,    ONLY : lr_restart => restart, magnons
  USE mp_pools,        ONLY : kunit
  USE klist,           ONLY : qnorm
  USE qpoint,          ONLY : xq
  USE cell_base,       ONLY : tpiba
  USE constants,       ONLY : eps8
  USE lsda_mod,        ONLY : lsda, nspin, current_spin
  USE scf,             ONLY : vrs, vltot, v
  USE gvecs,           ONLY : doublegrid
  USE io_global,       ONLY : ionode, ionode_id
  USE mp,              ONLY : mp_bcast
  USE mp_world,        ONLY : world_comm
  !
  IMPLICIT NONE
  !
  LOGICAL :: exst, nscf_found
  !
  CALL start_clock( 'lr_run_nscf' )
  !
  ! Restart: reuse the NSCF bands written by the first job instead of
  ! recomputing them. The Lanczos vectors saved for restart (evc1, evc1_old,
  ! d0psi, and Twfc for magnons) are expressed in the gauge of the ground-state
  ! orbitals of the first job (phases, rotations inside degenerate subspaces).
  !
  IF ( lr_restart ) THEN
     !
     IF ( ionode ) INQUIRE( FILE = TRIM(tmp_dir_lr) // TRIM(prefix) // &
                          & '.save/data-file-schema.xml', EXIST = nscf_found )
     CALL mp_bcast( nscf_found, ionode_id, world_comm )
     !
     IF ( nscf_found ) THEN
        !
        WRITE( stdout, '(/5x,"Restart: the NSCF bands at k and k+q are read from ",a)' ) &
             & TRIM(tmp_dir_lr) // TRIM(prefix) // '.save'
        !
        CALL clean_pw( .TRUE. )
        CALL close_files( .TRUE. )
        !
        wfc_dir = tmp_dir_lr
        tmp_dir = tmp_dir_lr
        !
        ! read_file calls divide_et_impera, which needs kunit (as set
        ! in lr_setup_nscf), and allocate_nlpot needs qnorm.
        !
        IF ( ABS(xq(1)) < eps8 .AND. ABS(xq(2)) < eps8 .AND. ABS(xq(3)) < eps8 ) THEN
           kunit = 1
        ELSEIF ( magnons ) THEN
           kunit = 6
        ELSE
           kunit = 2
        ENDIF
        qnorm = SQRT( xq(1)**2 + xq(2)**2 + xq(3)**2 ) * tpiba
        !
        CALL read_file()
        !
        ! Small group of q (also set in lr_setup_nscf)
        !
        CALL lr_smallgq( xq )
        !
        ! Total local potential on the smooth grid (set by init_run in the NSCF path)
        !
        IF ( .NOT. lsda ) current_spin = 1
        CALL set_vrs( vrs, vltot, v%of_r, 0, 0, dfftp%nnr, nspin, doublegrid )
        !
        CALL stop_clock( 'lr_run_nscf' )
        RETURN
        !
     ELSE
        !
        WRITE( stdout, '(/5x,"Restart: NSCF data not found in ",a,", recomputing them.")' ) &
             & TRIM(tmp_dir_lr)
        WRITE( stdout, '(5x,"WARNING: the restarted Lanczos chain may be inconsistent")' )
        !
     ENDIF
     !
  ENDIF
  !
  WRITE( stdout, '(/5x,28("-")," NSCF calculation ",28("-"))')
  !
  CALL clean_pw(.FALSE.)
  !   
  CALL close_files(.TRUE.)
  !
  ! From now on, work only on the _ph directory
  !
  wfc_dir = tmp_dir_lr
  tmp_dir = tmp_dir_lr
  !
  ! Setting the values for the nscf run
  !
  startingconfig    = 'input'
  starting_pot      = 'file'
  starting_wfc      = 'atomic'
  !
  IF (lrism) CALL rism_set_restart()
  !
  ! Do not confuse the below restart (from control_flags) with
  ! the one from the TDDFPT code (from lr_variables).
  !
  restart = .false.
  conv_ions = .true.  ! IT: maybe this is not needed
  !
  CALL fft_type_allocate ( dfftp, at, bg, gcutm,  intra_bgrp_comm, nyfft=nyfft )
  CALL fft_type_allocate ( dffts, at, bg, gcutms, intra_bgrp_comm, nyfft=nyfft )
  !
  ! Initialize variables for the non-scf calculations at k
  ! and k+q required by the linear response calculation at finite q.
  !
  CALL lr_setup_nscf ()
  !
  ! The variables igk_k and ngk are re-set up here (because there 
  ! are not only poins k but also points k+q) through the path:
  ! init_run -> allocate_wfc_k -> init_igk
  ! 
  CALL init_run()
  !
  ! Non-scf calculation
  !
  CALL non_scf()
  !
  ! Save information for further processing
  !
  CALL punch( 'all' ) 
  !
  CALL seqopn( 4, 'restart', 'UNFORMATTED', exst )
  CLOSE( UNIT = 4, STATUS = 'DELETE' )
  !
  CALL close_files(.TRUE.)
  !   
  CALL stop_clock( 'lr_run_nscf' )
  !
  RETURN
  !
END SUBROUTINE lr_run_nscf

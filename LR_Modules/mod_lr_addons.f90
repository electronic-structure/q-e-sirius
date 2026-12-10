MODULE mod_lr_addons

CONTAINS

  SUBROUTINE generate_qpw()
#if defined(__SIRIUS)
    USE mod_sirius
    USE kinds,      ONLY : DP
    USE ions_base,  ONLY : nsp
    USE gvect,      ONLY : ngm, g, gg
    USE uspp_param, ONLY : nh, lmaxq
    USE control_lr, ONLY : lgamma
    USE qpoint,     ONLY : xq
    USE cell_base,  ONLY : tpiba,omega
    !
    IMPLICIT NONE
    INTEGER :: iat, ih, jh, ijh, ig
    REAL(DP), ALLOCATABLE :: qmod (:), qg (:,:), ylmk0 (:,:)

    ALLOCATE (ylmk0(ngm , lmaxq * lmaxq))
    ALLOCATE (qmod (ngm))

    IF (.NOT.lgamma) THEN
      ALLOCATE (qg (3,  ngm))
      CALL setqmod (ngm, xq, g, qmod, qg)
      CALL ylmr2 (lmaxq * lmaxq, ngm, qg, qmod, ylmk0)
!$omp parallel do default(shared)
      DO ig = 1, ngm
        qmod (ig) = SQRT (qmod (ig) ) * tpiba
      ENDDO
!$omp end parallel do
      DEALLOCATE(qg)
    ELSE
      CALL ylmr2 (lmaxq * lmaxq, ngm, g, gg, ylmk0)
!$omp parallel do default(shared)
      DO ig = 1, ngm
        qmod (ig) = SQRT (gg (ig) ) * tpiba
      ENDDO
!$omp end parallel do
    ENDIF

    DO iat = 1, nsp
      IF (ALLOCATED(atom_type(iat)%qpw)) DEALLOCATE(atom_type(iat)%qpw)
      IF (ALLOCATED(atom_type(iat)%qpw_t)) DEALLOCATE(atom_type(iat)%qpw_t)
      ALLOCATE(atom_type(iat)%qpw( ngm, nh(iat) * (1 + nh(iat)) / 2 ))
      ALLOCATE(atom_type(iat)%qpw_t( nh(iat) * (1 + nh(iat)) / 2, ngm))
      ijh = 0
      DO ih = 1, nh (iat)
        DO jh = ih, nh (iat)
          ijh = ijh + 1
          CALL qvan2 (ngm, ih, jh, iat, qmod, omega, atom_type(iat)%qpw(:, ijh), ylmk0)
          atom_type(iat)%qpw_t(ijh, :) = atom_type(iat)%qpw(:, ijh)
        ENDDO
      ENDDO
    ENDDO

    DEALLOCATE(ylmk0, qmod)
#endif

  END SUBROUTINE

  SUBROUTINE sirius_lr_create_kq_handlers()
    !! Create the SIRIUS k-point and H(k+q) handlers (lr_kpoints, lr_hamiltonians)
    !! for every k+q point of the current q. Used by the SIRIUS linear solver
    !! in response_kernels. Requires h0_handler (sirius_create_hamiltonian).
#if defined(__SIRIUS)
    USE mod_sirius
    USE kinds,     ONLY : DP
    USE klist,     ONLY : xk, ngk, igk_k
    USE qpoint,    ONLY : nksq, ikqs
    USE gvect,     ONLY : mill
    USE cell_base, ONLY : at
    !
    IMPLICIT NONE
    INTEGER :: ik, ikq, ig, npwq
    INTEGER, ALLOCATABLE :: gkvec_loc(:,:)
    REAL(DP) :: vk(3)

    ALLOCATE(lr_kpoints(nksq))
    ALLOCATE(lr_hamiltonians(nksq))

    DO ik = 1, nksq
      ikq = ikqs(ik)
      npwq = ngk(ikq)

      ! Fractional coordinates of k+q.
      vk = MATMUL(TRANSPOSE(at), xk(:,ikq))

      ! Preserve the local G-vector ordering used by QE wavefunctions.
      ALLOCATE(gkvec_loc(3,npwq))
      DO ig = 1, npwq
        gkvec_loc(:,ig) = mill(:,igk_k(ig,ikq))
      ENDDO

      CALL sirius_create_kpoint(handler=sctx, vk=vk, num_gkvec_loc=npwq, gkvec_loc=gkvec_loc, &
          kp_handler=lr_kpoints(ik))

      CALL sirius_create_hamiltonian_k(h0_handler, lr_kpoints(ik), lr_hamiltonians(ik))

      DEALLOCATE(gkvec_loc)
    ENDDO
#endif
  END SUBROUTINE sirius_lr_create_kq_handlers

  SUBROUTINE sirius_lr_free_kq_handlers()
    !! Free the handlers created by sirius_lr_create_kq_handlers.
#if defined(__SIRIUS)
    USE mod_sirius
    !
    IMPLICIT NONE
    INTEGER :: ik

    IF (ALLOCATED(lr_kpoints)) THEN
      DO ik = 1, SIZE(lr_kpoints)
        CALL sirius_free_handler(lr_hamiltonians(ik))
        CALL sirius_free_handler(lr_kpoints(ik))
      ENDDO
      DEALLOCATE(lr_kpoints)
      DEALLOCATE(lr_hamiltonians)
    ENDIF
#endif
  END SUBROUTINE sirius_lr_free_kq_handlers


END MODULE

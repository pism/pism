/* Copyright (C) 2026 PISM Authors
 *
 * This file is part of PISM.
 *
 * PISM is free software; you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation; either version 3 of the License, or (at your option) any later
 * version.
 *
 * PISM is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License
 * along with PISM; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
 */

/*
 * Block sizes of coarse-level operators of geometric multigrid (PCMG).
 *
 * PCMG computes Galerkin coarse operators as products P^T A P. With PETSc 3.26.2 and
 * `seqaijcusparse` matrices the interpolation P (converted from MAIJ) has block size 1,
 * and so do the products. Everything that uses the block size is weaker then:
 *
 * - algebraic multigrid (GAMG) on the coarsest level treats the unknowns at a node as
 *   unrelated (4 to 12 times more iterations in ISMIP-HOM C with the Blatter solver),
 * - point-block Jacobi smoothers on coarse levels become Jacobi smoothers.
 */

#include "blatter.hh"

/*! Discard and rebuild the preconditioner used on the coarsest level of PCMG `pc`. */
static PetscErrorCode rebuild_coarse_solver(PC pc) {
  PetscFunctionBeginUser;
  KSP coarse;
  PC  coarse_pc;
  Mat A, P;
  PetscCall(PCMGGetCoarseSolve(pc, &coarse));
  PetscCall(KSPGetPC(coarse, &coarse_pc));
  // PCReset() releases operators: keep them
  PetscCall(KSPGetOperators(coarse, &A, &P));
  PetscCall(PetscObjectReference((PetscObject)A));
  PetscCall(PetscObjectReference((PetscObject)P));
  PetscCall(PCReset(coarse_pc));
  PetscCall(KSPSetOperators(coarse, A, P));
  PetscCall(MatDestroy(&A));
  PetscCall(MatDestroy(&P));
  PetscCall(KSPSetUp(coarse));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Discard and rebuild a smoother (its preconditioner and, for Chebyshev smoothers, its
 * eigenvalue estimates).
 */
static PetscErrorCode rebuild_smoother(KSP smoother) {
  PetscFunctionBeginUser;
  Mat A, P;
  // KSPReset() releases operators: keep them
  PetscCall(KSPGetOperators(smoother, &A, &P));
  PetscCall(PetscObjectReference((PetscObject)A));
  PetscCall(PetscObjectReference((PetscObject)P));
  PetscCall(KSPReset(smoother));
  PetscCall(KSPSetOperators(smoother, A, P));
  PetscCall(MatDestroy(&A));
  PetscCall(MatDestroy(&P));
  PetscCall(KSPSetUp(smoother));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*!
 * Make sure that coarse-level operators of the multigrid preconditioner have the block
 * size of the fine-level one.
 *
 * This is a KSP "pre-solve" callback. It sets up the preconditioner, corrects block
 * sizes and, if the coarsest operator was changed, rebuilds its preconditioner. Coarse
 * operators are re-used by PCMG, so this happens once.
 *
 * If `ctx` is not NULL, smoothers on the other levels that were changed are rebuilt,
 * too. This is needed if they depend on the block size (point-block Jacobi); it is not
 * done otherwise because rebuilding a Chebyshev smoother re-computes its eigenvalue
 * estimates.
 *
 * Options:
 *   -fix_level_block_sizes <bool>      default: true
 *   -discard_level_block_sizes <bool>  for testing on CPUs, where block sizes are right:
 *                                      set them to 1 first (default: false)
 */
PetscErrorCode fix_level_block_sizes(KSP ksp, Vec /*b*/, Vec /*x*/, void *ctx) {
  PetscFunctionBeginUser;

  PC        pc;
  PetscBool is_mg = PETSC_FALSE;
  PetscCall(KSPGetPC(ksp, &pc));
  PetscCall(PetscObjectTypeCompare((PetscObject)pc, PCMG, &is_mg));
  if (not is_mg) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  // creates coarse-level operators
  PetscCall(KSPSetUp(ksp));

  Mat      A, P;
  PetscInt bs = 1, levels = 0;
  PetscCall(KSPGetOperators(ksp, &A, &P));
  PetscCall(MatGetBlockSize(P, &bs));
  PetscCall(PCMGGetLevels(pc, &levels));

  PetscBool fix = PETSC_TRUE, discard = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-fix_level_block_sizes", &fix, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-discard_level_block_sizes", &discard, NULL));
  if (discard) {
    for (PetscInt l = 0; l < levels - 1; ++l) {
      KSP smoother;
      Mat Al, Pl;
      PetscCall(PCMGGetSmoother(pc, l, &smoother));
      PetscCall(KSPGetOperators(smoother, &Al, &Pl));
      PetscCall(MatSetBlockSize(Pl, 1));
      if (Al != Pl) {
        PetscCall(MatSetBlockSize(Al, 1));
      }
    }
  }

  if (not fix) {
    PetscFunctionReturn(PETSC_SUCCESS);
  }

  const bool rebuild_smoothers = (ctx != NULL);

  bool coarsest_changed = false;
  for (PetscInt l = 0; l < levels - 1; ++l) {
    KSP      smoother;
    Mat      Al, Pl;
    PetscInt level_bs = 1;
    PetscCall(PCMGGetSmoother(pc, l, &smoother));
    PetscCall(KSPGetOperators(smoother, &Al, &Pl));
    PetscCall(MatGetBlockSize(Pl, &level_bs));
    if (level_bs != bs) {
      PetscCall(MatSetBlockSize(Pl, bs));
      if (Al != Pl) {
        PetscCall(MatSetBlockSize(Al, bs));
      }
      if (l == 0) {
        coarsest_changed = true;
      } else if (rebuild_smoothers) {
        PetscCall(rebuild_smoother(smoother));
      }
    }
  }

  if (coarsest_changed) {
    PetscCall(rebuild_coarse_solver(pc));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

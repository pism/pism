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

/* Comparisons of matrices and vectors used by -verify. */

#include "blatter.hh"

/*! Relative difference of two matrices in the Frobenius norm, using rows selected by
 *  `rows` (a vector of zeros and ones).
 *
 * Rows corresponding to prescribed degrees of freedom contain ones on the diagonal; they
 * are excluded so that they cannot hide differences in "interesting" rows, which are
 * many orders of magnitude smaller because of the scaling of the equations.
 */
PetscErrorCode matrix_difference(Mat A, Mat B, Vec rows, PetscReal *result) {
  PetscFunctionBeginUser;
  Mat       D, A_rows;
  PetscReal norm_A, norm_D;
  PetscCall(MatDuplicate(A, MAT_COPY_VALUES, &D));
  PetscCall(MatSetOption(D, MAT_NEW_NONZERO_LOCATION_ERR, PETSC_FALSE));
  PetscCall(MatAXPY(D, -1.0, B, DIFFERENT_NONZERO_PATTERN));
  PetscCall(MatDiagonalScale(D, rows, NULL));
  PetscCall(MatNorm(D, NORM_FROBENIUS, &norm_D));
  PetscCall(MatDuplicate(A, MAT_COPY_VALUES, &A_rows));
  PetscCall(MatDiagonalScale(A_rows, rows, NULL));
  PetscCall(MatNorm(A_rows, NORM_FROBENIUS, &norm_A));
  PetscCall(MatDestroy(&D));
  PetscCall(MatDestroy(&A_rows));
  *result = norm_A > 0.0 ? norm_D / norm_A : norm_D;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*! Relative difference of two vectors using entries selected by `rows`. Modifies `a`. */
PetscErrorCode vector_difference(Vec a, Vec b, Vec rows, Vec work, PetscReal *result) {
  PetscFunctionBeginUser;
  PetscReal norm, difference;
  PetscCall(VecPointwiseMult(work, b, rows));
  PetscCall(VecNorm(work, NORM_2, &norm));
  PetscCall(VecAXPY(a, -1.0, b));
  PetscCall(VecPointwiseMult(a, a, rows));
  PetscCall(VecNorm(a, NORM_2, &difference));
  *result = norm > 0.0 ? difference / norm : difference;
  PetscFunctionReturn(PETSC_SUCCESS);
}

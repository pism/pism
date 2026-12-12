static const char help[] =
  "Computes Y = a X + Y using MatAXPY() with SUBSET_NONZERO_PATTERN, where most rows of X\n"
  "are empty, and compares the result to the same computation using MATAIJ.\n\n"
  "CPU (the difference should be zero):\n"
  "  ./petsc-axpy-compressed-row\n"
  "GPU (CUDA):\n"
  "  ./petsc-axpy-compressed-row -mat_type aijcusparse\n\n"
  "Options:\n"
  "  -n <N>             number of rows and columns (default: 32000)\n"
  "  -keep <k>          every k-th row of X is not empty (default: 8, i.e. 87.5% of the rows\n"
  "                     are empty; PETSc uses compressed row storage if 60% or more are)\n"
  "  -y_empty_rows      rows that are empty in X are empty in Y, too (default: Y has no\n"
  "                     empty rows)\n"
  "  -different_pattern use DIFFERENT_NONZERO_PATTERN instead of SUBSET_NONZERO_PATTERN\n"
  "  -aypx              use MatAYPX(Y, a, X, ...), i.e. Y = a Y + X, as PCGAMG does\n\n";

/*
  X and Y are N x N matrices. With "-keep k" row i of X is empty unless i is divisible by k.

    X: row i has entries in columns i and i + 1 (if i is divisible by k)
    Y: row i has entries in columns i - 1, i and i + 1 (in all rows or, with -y_empty_rows,
       in the non-empty rows of X)

  so the nonzero pattern of X is a subset of the nonzero pattern of Y.

  The "test" matrices use the type selected using -mat_type, "reference" matrices are
  MATAIJ.
*/

#include <petscmat.h>

static PetscErrorCode CreateMatrix(MPI_Comm comm, PetscInt N, PetscInt keep, PetscBool is_x, PetscBool reference, Mat *result)
{
  Mat      A;
  PetscInt start, end, empty = 0, empty_total = 0;

  PetscFunctionBeginUser;
  PetscCall(MatCreate(comm, &A));
  PetscCall(MatSetSizes(A, PETSC_DECIDE, PETSC_DECIDE, N, N));
  if (reference) {
    PetscCall(MatSetType(A, MATAIJ));
  } else {
    PetscCall(MatSetFromOptions(A));
  }
  PetscCall(MatSeqAIJSetPreallocation(A, 3, NULL));
  PetscCall(MatMPIAIJSetPreallocation(A, 3, NULL, 2, NULL));

  PetscCall(MatGetOwnershipRange(A, &start, &end));
  for (PetscInt i = start; i < end; ++i) {
    PetscInt    n = 0, cols[3];
    PetscScalar v[3];

    if (i % keep != 0) {
      empty += 1;
      continue;
    }
    for (PetscInt j = (is_x ? i : i - 1); j <= i + 1; ++j) {
      if (j < 0 || j >= N) continue;
      cols[n] = j;
      v[n]    = is_x ? 1.0 + 0.01 * (PetscReal)(i % 13) + 0.1 * (PetscReal)(j - i) : 2.0 + 0.02 * (PetscReal)(i % 7) - 0.3 * (PetscReal)(j - i);
      n += 1;
    }
    PetscCall(MatSetValues(A, 1, &i, n, cols, v, INSERT_VALUES));
  }
  PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));

  if (!reference) {
    MatType type;
    PetscCall(MPIU_Allreduce(&empty, &empty_total, 1, MPIU_INT, MPI_SUM, comm));
    PetscCall(MatGetType(A, &type));
    PetscCall(PetscPrintf(comm, "%s: type %s, %" PetscInt_FMT " x %" PetscInt_FMT ", %" PetscInt_FMT " empty rows (%.1f%%)\n", is_x ? "X" : "Y", type, N, N, empty_total,
                          100.0 * (double)empty_total / (double)N));
  }
  *result = A;
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv)
{
  MPI_Comm     comm;
  PetscInt     N = 32000, keep = 8;
  PetscBool    y_empty_rows = PETSC_FALSE, different = PETSC_FALSE, aypx = PETSC_FALSE;
  PetscScalar  a = -0.7;
  Mat          X[2], Y[2], Y_host, D;
  Vec          v, w[2];
  PetscReal    norm[2], difference, w_norm;
  MatStructure str;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  comm = PETSC_COMM_WORLD;
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-n", &N, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-keep", &keep, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-y_empty_rows", &y_empty_rows, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-different_pattern", &different, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-aypx", &aypx, NULL));
  PetscCheck(keep >= 1, comm, PETSC_ERR_ARG_OUTOFRANGE, "-keep has to be positive");
  str = different ? DIFFERENT_NONZERO_PATTERN : SUBSET_NONZERO_PATTERN;

  /* index 0: test, index 1: reference */
  for (PetscInt k = 0; k < 2; ++k) {
    PetscBool reference = k == 1 ? PETSC_TRUE : PETSC_FALSE;

    PetscCall(CreateMatrix(comm, N, keep, PETSC_TRUE, reference, &X[k]));
    PetscCall(CreateMatrix(comm, N, y_empty_rows ? keep : 1, PETSC_FALSE, reference, &Y[k]));
  }

  PetscCall(PetscPrintf(comm, "%s with %s\n", aypx ? "MatAYPX(Y, a, X): Y = a Y + X" : "MatAXPY(Y, a, X): Y = a X + Y", different ? "DIFFERENT_NONZERO_PATTERN" : "SUBSET_NONZERO_PATTERN"));

  for (PetscInt k = 0; k < 2; ++k) {
    if (aypx) {
      PetscCall(MatAYPX(Y[k], a, X[k], str));
    } else {
      PetscCall(MatAXPY(Y[k], a, X[k], str));
    }
    PetscCall(MatNorm(Y[k], NORM_FROBENIUS, &norm[k]));
  }
  PetscCall(PetscPrintf(comm, "Frobenius norm of the result: %g (reference: %g)\n", (double)norm[0], (double)norm[1]));

  /* the difference of the results as matrices */
  PetscCall(MatConvert(Y[0], MATAIJ, MAT_INITIAL_MATRIX, &Y_host));
  PetscCall(MatDuplicate(Y[1], MAT_COPY_VALUES, &D));
  PetscCall(MatAXPY(D, -1.0, Y_host, DIFFERENT_NONZERO_PATTERN));
  PetscCall(MatNorm(D, NORM_FROBENIUS, &difference));
  PetscCall(PetscPrintf(comm, "result - reference:       relative difference %.3e%s\n", (double)(difference / norm[1]), difference > 1e-12 * norm[1] ? " <=== DIFFERENT" : ""));

  /* the difference of the results applied to a vector */
  PetscCall(MatCreateVecs(Y[1], &v, &w[1]));
  PetscCall(VecDuplicate(w[1], &w[0]));
  {
    PetscInt     start, end;
    PetscScalar *array;

    PetscCall(VecGetOwnershipRange(v, &start, &end));
    PetscCall(VecGetArray(v, &array));
    for (PetscInt i = start; i < end; ++i) array[i - start] = 1.0 + 0.5 * PetscSinReal(0.37 * (PetscReal)i);
    PetscCall(VecRestoreArray(v, &array));
  }
  {
    Vec v_test, w_test;

    PetscCall(MatCreateVecs(Y[0], &v_test, &w_test));
    PetscCall(VecCopy(v, v_test));
    PetscCall(MatMult(Y[0], v_test, w_test));
    PetscCall(VecCopy(w_test, w[0]));
    PetscCall(VecDestroy(&v_test));
    PetscCall(VecDestroy(&w_test));
  }
  PetscCall(MatMult(Y[1], v, w[1]));
  PetscCall(VecNorm(w[1], NORM_2, &w_norm));
  PetscCall(VecAXPY(w[0], -1.0, w[1]));
  PetscCall(VecNorm(w[0], NORM_2, &difference));
  PetscCall(PetscPrintf(comm, "(result - reference) v:   relative difference %.3e%s\n", (double)(difference / w_norm), difference > 1e-12 * w_norm ? " <=== DIFFERENT" : ""));

  PetscCall(VecDestroy(&v));
  PetscCall(VecDestroy(&w[0]));
  PetscCall(VecDestroy(&w[1]));
  PetscCall(MatDestroy(&D));
  PetscCall(MatDestroy(&Y_host));
  for (PetscInt k = 0; k < 2; ++k) {
    PetscCall(MatDestroy(&X[k]));
    PetscCall(MatDestroy(&Y[k]));
  }
  PetscCall(PetscFinalize());
  return 0;
}

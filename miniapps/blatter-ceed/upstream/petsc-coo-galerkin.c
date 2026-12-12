static const char help[] =
  "Compares a matrix assembled using MatSetValuesCOO(), its Galerkin coarse operator\n"
  "C = P^T A P (MatPtAP()) and, optionally, a multigrid solve to the same things built using\n"
  "MATAIJ and standard vectors.\n\n"
  "CPU (all differences should be zero):\n"
  "  ./petsc-coo-galerkin\n"
  "GPU (CUDA):\n"
  "  ./petsc-coo-galerkin -dm_mat_type aijcusparse -dm_vec_type cuda\n\n"
  "Options:\n"
  "  -n <N>          number of grid nodes (odd; default: 65)\n"
  "  -assemblies <k> number of assemblies (default: 2)\n"
  "  -host_values    pass values in host memory to MatSetValuesCOO()\n"
  "  -use_setvalues  use MatSetValues() instead of MatSetValuesCOO()\n"
  "  -sync_host      call MatSeqAIJGetArrayRead() after MatSetValuesCOO()\n"
  "  -solve          solve using KSP (use -pc_type mg etc. to select the solver)\n\n";

/*
  A 1D DMDA with 2 degrees of freedom per node. The matrix is block tridiagonal:

    diagonal blocks      [3 + a_i + s,  0.3; 0.3,  3 + b_i + s]
    off-diagonal blocks  -I

  where a_i = 0.1 (i mod 7), b_i = 0.2 (i mod 5) and s = k (i mod 3) changes with the
  assembly number k = 0, 1, ...

  "test" objects use types selected using -dm_mat_type and -dm_vec_type; "reference"
  objects use MATAIJ and VECSTANDARD.
*/

#include <petscdmda.h>
#include <petscksp.h>

typedef struct {
  const char *name;
  DM          dm, dm_coarse;
  Mat         A, P, C;
  Vec         values; /* values passed to MatSetValuesCOO() */
  PetscInt    n, *coo_i, *coo_j;
  PetscBool   use_setvalues;
  KSP         ksp;
} Problem;

static PetscErrorCode ProblemCreate(MPI_Comm comm, PetscInt N, PetscBool reference, PetscBool use_setvalues, Problem *p)
{
  PetscInt  xs, xm, n = 0;
  PetscInt *coo_i, *coo_j;
  VecType   vec_type;

  PetscFunctionBeginUser;
  p->name = reference ? "reference" : "test";
  p->C    = NULL;
  PetscCall(DMDACreate1d(comm, DM_BOUNDARY_NONE, N, 2, 1, NULL, &p->dm));
  if (reference) {
    PetscCall(DMSetMatType(p->dm, MATAIJ));
    PetscCall(DMSetVecType(p->dm, VECSTANDARD));
  } else {
    PetscCall(DMSetFromOptions(p->dm));
  }
  PetscCall(DMSetUp(p->dm));
  PetscCall(DMCoarsen(p->dm, comm, &p->dm_coarse));
  PetscCall(DMCreateInterpolation(p->dm_coarse, p->dm, &p->P, NULL));
  PetscCall(DMCreateMatrix(p->dm, &p->A));

  /* the sparsity pattern; see ProblemAssemble() for values */
  PetscCall(DMDAGetCorners(p->dm, &xs, NULL, NULL, &xm, NULL, NULL));
  PetscCall(PetscMalloc2(8 * xm, &coo_i, 8 * xm, &coo_j));
  for (PetscInt i = xs; i < xs + xm; ++i) {
    for (PetscInt c = 0; c < 2; ++c) {
      for (PetscInt d = 0; d < 2; ++d) {
        coo_i[n] = 2 * i + c;
        coo_j[n] = 2 * i + d;
        ++n;
      }
      if (i > 0) {
        coo_i[n] = 2 * i + c;
        coo_j[n] = 2 * (i - 1) + c;
        ++n;
      }
      if (i < N - 1) {
        coo_i[n] = 2 * i + c;
        coo_j[n] = 2 * (i + 1) + c;
        ++n;
      }
    }
  }
  p->n             = n;
  p->coo_i         = coo_i;
  p->coo_j         = coo_j;
  p->use_setvalues = use_setvalues;
  if (!use_setvalues) PetscCall(MatSetPreallocationCOO(p->A, n, coo_i, coo_j));

  PetscCall(DMGetVecType(p->dm, &vec_type));
  PetscCall(VecCreate(PETSC_COMM_SELF, &p->values));
  PetscCall(VecSetSizes(p->values, n, n));
  PetscCall(VecSetType(p->values, vec_type));

  PetscCall(KSPCreate(comm, &p->ksp));
  PetscCall(KSPSetDM(p->ksp, p->dm));
  PetscCall(KSPSetDMActive(p->ksp, KSP_DMACTIVE_ALL, PETSC_FALSE));
  PetscCall(KSPSetFromOptions(p->ksp));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode ProblemDestroy(Problem *p)
{
  PetscFunctionBeginUser;
  PetscCall(KSPDestroy(&p->ksp));
  PetscCall(PetscFree2(p->coo_i, p->coo_j));
  PetscCall(VecDestroy(&p->values));
  PetscCall(MatDestroy(&p->C));
  PetscCall(MatDestroy(&p->P));
  PetscCall(MatDestroy(&p->A));
  PetscCall(DMDestroy(&p->dm_coarse));
  PetscCall(DMDestroy(&p->dm));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Assemble A (assembly number k) and compute C = P^T A P */
static PetscErrorCode ProblemAssemble(Problem *p, PetscInt k, PetscBool host_values, PetscBool sync_host)
{
  PetscInt           xs, xm, N, n = 0;
  PetscScalar       *v;
  const PetscScalar *values;
  PetscMemType       mem_type = PETSC_MEMTYPE_HOST;

  PetscFunctionBeginUser;
  PetscCall(DMDAGetInfo(p->dm, NULL, &N, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL));
  PetscCall(DMDAGetCorners(p->dm, &xs, NULL, NULL, &xm, NULL, NULL));
  PetscCall(VecGetArrayWrite(p->values, &v));
  for (PetscInt i = xs; i < xs + xm; ++i) {
    PetscReal s = (PetscReal)(k * (i % 3));
    for (PetscInt c = 0; c < 2; ++c) {
      for (PetscInt d = 0; d < 2; ++d) {
        if (c == d) v[n++] = 3.0 + (c == 0 ? 0.1 * (i % 7) : 0.2 * (i % 5)) + s;
        else v[n++] = 0.3;
      }
      if (i > 0) v[n++] = -1.0;
      if (i < N - 1) v[n++] = -1.0;
    }
  }
  PetscCall(VecRestoreArrayWrite(p->values, &v));

  if (p->use_setvalues) {
    PetscCall(VecGetArrayRead(p->values, &values));
    for (PetscInt j = 0; j < p->n; ++j) PetscCall(MatSetValue(p->A, p->coo_i[j], p->coo_j[j], values[j], INSERT_VALUES));
    PetscCall(VecRestoreArrayRead(p->values, &values));
    PetscCall(MatAssemblyBegin(p->A, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(p->A, MAT_FINAL_ASSEMBLY));
  } else if (host_values) {
    PetscCall(VecGetArrayRead(p->values, &values));
    PetscCall(MatSetValuesCOO(p->A, values, INSERT_VALUES));
    PetscCall(VecRestoreArrayRead(p->values, &values));
  } else {
    /* a pointer to device memory if p->values is a GPU vector */
    PetscCall(VecGetArrayReadAndMemType(p->values, &values, &mem_type));
    PetscCall(MatSetValuesCOO(p->A, values, INSERT_VALUES));
    PetscCall(VecRestoreArrayReadAndMemType(p->values, &values));
  }
  if (k == 0) {
    PetscCall(PetscPrintf(PetscObjectComm((PetscObject)p->A), "%-9s values passed to %s are in %s memory\n", p->name,
                          p->use_setvalues ? "MatSetValues()" : "MatSetValuesCOO()", PetscMemTypeHost(mem_type) ? "host" : "device"));
  }

  if (sync_host) {
    PetscBool is_seq;

    PetscCall(PetscObjectBaseTypeCompare((PetscObject)p->A, MATSEQAIJ, &is_seq));
    if (is_seq) {
      const PetscScalar *a;

      PetscCall(MatSeqAIJGetArrayRead(p->A, &a));
      PetscCall(MatSeqAIJRestoreArrayRead(p->A, &a));
    }
  }

  PetscCall(MatPtAP(p->A, p->P, k == 0 ? MAT_INITIAL_MATRIX : MAT_REUSE_MATRIX, 2.0, &p->C));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* max |a - b| / max |b| */
static PetscErrorCode Difference(Vec a, Vec b, PetscReal *result)
{
  const PetscScalar *aa, *bb;
  PetscInt           n;
  PetscReal          local[2] = {0.0, 0.0}, global[2];

  PetscFunctionBeginUser;
  PetscCall(VecGetLocalSize(a, &n));
  PetscCall(VecGetArrayRead(a, &aa));
  PetscCall(VecGetArrayRead(b, &bb));
  for (PetscInt i = 0; i < n; ++i) {
    local[0] = PetscMax(local[0], PetscAbsScalar(aa[i] - bb[i]));
    local[1] = PetscMax(local[1], PetscAbsScalar(bb[i]));
  }
  PetscCall(VecRestoreArrayRead(a, &aa));
  PetscCall(VecRestoreArrayRead(b, &bb));
  PetscCallMPI(MPIU_Allreduce(local, global, 2, MPIU_REAL, MPIU_MAX, PetscObjectComm((PetscObject)a)));
  *result = global[1] > 0.0 ? global[0] / global[1] : global[0];
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* x_i = 1.5 + sin(0.1 i) */
static PetscErrorCode FillVector(Vec x)
{
  PetscScalar *xx;
  PetscInt     start, n;

  PetscFunctionBeginUser;
  PetscCall(VecGetOwnershipRange(x, &start, NULL));
  PetscCall(VecGetLocalSize(x, &n));
  PetscCall(VecGetArrayWrite(x, &xx));
  for (PetscInt i = 0; i < n; ++i) xx[i] = 1.5 + PetscSinReal(0.1 * (PetscReal)(start + i));
  PetscCall(VecRestoreArrayWrite(x, &xx));
  PetscFunctionReturn(PETSC_SUCCESS);
}

typedef enum {
  DIAGONAL,
  MULT
} Operation;

/* Apply an operation to the test and the reference matrix, report the difference */
static PetscErrorCode Compare(const char *what, Operation op, Mat test, Mat reference)
{
  Vec       x[2], y[2];
  Mat       M[2];
  PetscReal difference;

  PetscFunctionBeginUser;
  M[0] = test;
  M[1] = reference;
  for (PetscInt j = 0; j < 2; ++j) {
    PetscCall(MatCreateVecs(M[j], &x[j], &y[j]));
    PetscCall(FillVector(x[j]));
    switch (op) {
    case DIAGONAL:
      PetscCall(MatGetDiagonal(M[j], y[j]));
      break;
    case MULT:
      PetscCall(MatMult(M[j], x[j], y[j]));
      break;
    }
  }
  PetscCall(Difference(y[0], y[1], &difference));
  PetscCall(PetscPrintf(PetscObjectComm((PetscObject)test), "  %-28s relative difference %9.3e %s\n", what, (double)difference,
                        difference > 1e-10 ? "<=== DIFFERENT" : ""));
  for (PetscInt j = 0; j < 2; ++j) {
    PetscCall(VecDestroy(&x[j]));
    PetscCall(VecDestroy(&y[j]));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode ReportMatrix(const char *problem, const char *name, Mat M)
{
  MatType  type;
  PetscInt rbs, cbs, m, n;

  PetscFunctionBeginUser;
  PetscCall(MatGetType(M, &type));
  PetscCall(MatGetBlockSizes(M, &rbs, &cbs));
  PetscCall(MatGetSize(M, &m, &n));
  PetscCall(PetscPrintf(PetscObjectComm((PetscObject)M), "%-9s %-12s type %-16s size %5" PetscInt_FMT " x %5" PetscInt_FMT ", block sizes %" PetscInt_FMT ", %" PetscInt_FMT "\n",
                        problem, name, type, m, n, rbs, cbs));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode Solve(Problem *p)
{
  Vec                x, b;
  PC                 pc;
  PetscBool          is_mg;
  PetscInt           its;
  PetscReal          rnorm;
  KSPConvergedReason reason;

  PetscFunctionBeginUser;
  PetscCall(MatCreateVecs(p->A, &x, &b));
  PetscCall(FillVector(b));
  PetscCall(KSPSetOperators(p->ksp, p->A, p->A));
  PetscCall(KSPSolve(p->ksp, b, x));
  PetscCall(KSPGetIterationNumber(p->ksp, &its));
  PetscCall(KSPGetResidualNorm(p->ksp, &rnorm));
  PetscCall(KSPGetConvergedReason(p->ksp, &reason));
  PetscCall(PetscPrintf(PetscObjectComm((PetscObject)p->A), "  %-9s KSP: %4" PetscInt_FMT " iterations, residual norm %9.3e, %s\n", p->name, its, (double)rnorm,
                        KSPConvergedReasons[reason]));

  PetscCall(KSPGetPC(p->ksp, &pc));
  PetscCall(PetscObjectTypeCompare((PetscObject)pc, PCMG, &is_mg));
  if (is_mg) {
    KSP coarse;
    Mat Ac, Pc;

    PetscCall(PCMGGetCoarseSolve(pc, &coarse));
    PetscCall(KSPGetOperators(coarse, &Ac, &Pc));
    PetscCall(ReportMatrix("  PCMG", "coarse op.", Pc));
  }
  PetscCall(VecDestroy(&x));
  PetscCall(VecDestroy(&b));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv)
{
  Problem   test, reference;
  PetscInt  N = 65, assemblies = 2;
  PetscBool host_values = PETSC_FALSE, sync_host = PETSC_FALSE, solve = PETSC_FALSE, use_setvalues = PETSC_FALSE;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-n", &N, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-assemblies", &assemblies, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-host_values", &host_values, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-sync_host", &sync_host, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-solve", &solve, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-use_setvalues", &use_setvalues, NULL));

  PetscCall(ProblemCreate(PETSC_COMM_WORLD, N, PETSC_FALSE, use_setvalues, &test));
  PetscCall(ProblemCreate(PETSC_COMM_WORLD, N, PETSC_TRUE, PETSC_FALSE, &reference));

  for (PetscInt k = 0; k < assemblies; ++k) {
    PetscCall(ProblemAssemble(&test, k, host_values, sync_host));
    PetscCall(ProblemAssemble(&reference, k, PETSC_TRUE, PETSC_FALSE));

    if (k == 0) {
      Problem *p[2] = {&test, &reference};

      for (PetscInt j = 0; j < 2; ++j) {
        PetscCall(ReportMatrix(p[j]->name, "A", p[j]->A));
        PetscCall(ReportMatrix(p[j]->name, "P", p[j]->P));
        PetscCall(ReportMatrix(p[j]->name, "C = P^T A P", p[j]->C));
      }
    }

    {
      PetscReal norms[4];

      PetscCall(MatNorm(test.A, NORM_FROBENIUS, &norms[0]));
      PetscCall(MatNorm(reference.A, NORM_FROBENIUS, &norms[1]));
      PetscCall(MatNorm(test.C, NORM_FROBENIUS, &norms[2]));
      PetscCall(MatNorm(reference.C, NORM_FROBENIUS, &norms[3]));
      PetscCall(PetscPrintf(PETSC_COMM_WORLD, "assembly %" PetscInt_FMT " (MatPtAP with %s): test versus reference\n", k,
                            k == 0 ? "MAT_INITIAL_MATRIX" : "MAT_REUSE_MATRIX"));
      PetscCall(PetscPrintf(PETSC_COMM_WORLD, "  Frobenius norms: A %g (reference: %g), C %g (reference: %g)\n", (double)norms[0], (double)norms[1],
                            (double)norms[2], (double)norms[3]));
    }
    PetscCall(Compare("diagonal of A", DIAGONAL, test.A, reference.A));
    PetscCall(Compare("A x", MULT, test.A, reference.A));
    PetscCall(Compare("diagonal of C", DIAGONAL, test.C, reference.C));
    PetscCall(Compare("C x", MULT, test.C, reference.C));
    if (solve) {
      PetscCall(Solve(&test));
      PetscCall(Solve(&reference));
    }
  }

  PetscCall(ProblemDestroy(&test));
  PetscCall(ProblemDestroy(&reference));
  PetscCall(PetscFinalize());
  return 0;
}

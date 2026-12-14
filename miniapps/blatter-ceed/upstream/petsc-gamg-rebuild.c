static const char help[] =
  "Sets up PCGAMG on a Galerkin coarse operator C = P^T A P of a 2D DMDA matrix with 4\n"
  "degrees of freedom per node, optionally setting the block size of C and building\n"
  "GAMG a second time. Looks for the combination that makes the GAMG setup hang with\n"
  "SEQAIJCUSPARSE matrices.\n\n"
  "CPU:\n"
  "  ./petsc-gamg-rebuild\n"
  "GPU (CUDA), the suspected combination:\n"
  "  ./petsc-gamg-rebuild -dm_mat_type aijcusparse -dm_vec_type cuda \\\n"
  "      -set_block_size after -rebuild reset\n\n"
  "Options:\n"
  "  -m <M>       number of grid nodes in each direction on the finest grid (default: 80)\n"
  "  -dof <n>     degrees of freedom per node (default: 4)\n"
  "  -levels <n>  number of grids; GAMG is used on the coarsest (default: 3, i.e.\n"
  "               80 -> 40 -> 20 nodes)\n"
  "  -periodic <bool>  periodic in both directions (default: true)\n"
  "  -coupling <b>     strength of the coupling of unknowns at a node (default: 100)\n"
  "  -load <file>      read the finest grid matrix from a PETSc binary file (it has to\n"
  "               match -m, -dof and -periodic) instead of assembling the one described\n"
  "               below\n"
  "  -poison_heap <MB> before anything else, fill this much heap memory with 0xFF bytes\n"
  "               and free it, so that memory PETSc allocates later and does not\n"
  "               initialize is not zero (glibc; at most 30; default: 0, i.e. off)\n"
  "  -use_ptap <bool>  compute coarse operators using MatPtAP() instead of MatGalerkin(),\n"
  "               which PCMG uses (default: false)\n"
  "  -discard_block_size <bool>  set the block size of C to 1 first (this is what happens\n"
  "               with SEQAIJCUSPARSE matrices; for CPU runs; default: false)\n"
  "  -set_block_size <never,before,after>  set the block size of C to the number of\n"
  "               degrees of freedom: never, before the first GAMG setup or after it\n"
  "               (default: never)\n"
  "  -rebuild <none,reset,new>  build GAMG a second time: no, after PCReset(), or using a\n"
  "               new KSP and PC (default: none)\n\n";

/*
  A 2D DMDA with M x M nodes, `dof` degrees of freedom per node, a box stencil. The fine
  grid matrix is

    A = L (x) N + I (x) (b K + 0.01 I)

  where L is the graph Laplacian of the 9-point stencil, N = I + 0.05 (J - I) (J is the
  matrix of ones) couples all unknowns of neighboring nodes, and K couples the unknowns c
  and c + dof/2 of a node: K = [1, -1; -1, 1] (x) I. A is symmetric positive definite and
  has 9 dof entries in a row. (This imitates a depth-integrated ice flow model with two
  velocities per node that are tied to each other by basal friction.)

  Coarse operators are Galerkin products with the interpolation from DMCreateInterpolation(),
  computed using MatGalerkin() as in PCMG with -pc_mg_galerkin.

  With -use_ptap they are computed using MatPtAP(). With SEQAIJCUSPARSE matrices (PETSc
  3.26.2) the second product, C2 = P2^T C1 P2, is a matrix of zeros then: the values of
  C1 are on the GPU only. (MatGalerkin() looks for zero rows of its result, and that
  copies the values to the host.)

  Prints a line before each step, so that the output shows where it hangs.
*/

#include <stdlib.h>
#include <string.h>

#include <petscdmda.h>
#include <petscksp.h>

/*
  Make uninitialized memory visible: with glibc, large blocks come straight from the
  kernel (zeros) the first time, so code that reads memory it never wrote sees zeros in
  a short run and whatever was freed before in a long one.

  Freeing a large block raises glibc's threshold for such blocks (to at most 32 MB), so
  the second block comes from the heap and stays there when freed, with its contents.
  A double made of 0xFF bytes is a NaN with all bits set.
*/
static PetscErrorCode PoisonHeap(PetscInt megabytes)
{
  size_t n = (size_t)megabytes << 20;
  void  *p;

  PetscFunctionBeginUser;
  PetscCheck(megabytes <= 30, PETSC_COMM_WORLD, PETSC_ERR_ARG_OUTOFRANGE, "-poison_heap: at most 30 (MB)");
  p = malloc((size_t)31 << 20);
  free(p);
  p = malloc(n);
  PetscCheck(p, PETSC_COMM_WORLD, PETSC_ERR_MEM, "malloc() failed");
  memset(p, 0xFF, n);
  free(p);
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "filled %d MB of heap memory with 0xFF bytes and freed it\n", (int)megabytes));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode Assemble(DM da, PetscReal coupling, Mat A)
{
  DMDALocalInfo info;
  PetscInt      dof;
  MatStencil   *row, *col;
  PetscScalar  *v;

  PetscFunctionBeginUser;
  PetscCall(DMDAGetLocalInfo(da, &info));
  dof = info.dof;
  PetscCall(PetscMalloc3(dof, &row, dof, &col, dof * dof, &v));
  for (PetscInt j = info.ys; j < info.ys + info.ym; j++) {
    for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
      PetscInt neighbors = 0;

      for (PetscInt c = 0; c < dof; c++) {
        row[c].i = i;
        row[c].j = j;
        row[c].k = 0;
        row[c].c = c;
      }
      for (PetscInt dj = -1; dj <= 1; dj++) {
        for (PetscInt di = -1; di <= 1; di++) {
          PetscInt ni = i + di, nj = j + dj;

          if (di == 0 && dj == 0) continue;
          if (info.bx != DM_BOUNDARY_PERIODIC && (ni < 0 || ni >= info.mx)) continue;
          if (info.by != DM_BOUNDARY_PERIODIC && (nj < 0 || nj >= info.my)) continue;
          neighbors++;
          for (PetscInt c = 0; c < dof; c++) {
            col[c].i = ni;
            col[c].j = nj;
            col[c].k = 0;
            col[c].c = c;
            for (PetscInt d = 0; d < dof; d++) v[c * dof + d] = (c == d) ? -1.0 : -0.05;
          }
          PetscCall(MatSetValuesStencil(A, dof, row, dof, col, v, INSERT_VALUES));
        }
      }
      for (PetscInt c = 0; c < dof; c++) {
        for (PetscInt d = 0; d < dof; d++) v[c * dof + d] = neighbors * ((c == d) ? 1.0 : 0.05);
        v[c * dof + c] += 0.01;
        if (dof % 2 == 0) {
          PetscInt other = (c + dof / 2) % dof;

          v[c * dof + c] += coupling;
          v[c * dof + other] -= coupling;
        }
      }
      PetscCall(MatSetValuesStencil(A, dof, row, dof, row, v, INSERT_VALUES));
    }
  }
  PetscCall(PetscFree3(row, col, v));
  PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* MATMAIJ (the type of P on CPUs) does not support MatGetInfo() */
static PetscErrorCode Report(const char *name, Mat A)
{
  MatType   type;
  MatInfo   info;
  PetscInt  m, n, rbs, cbs;
  PetscBool maij;
  MPI_Comm  comm = PetscObjectComm((PetscObject)A);

  PetscFunctionBeginUser;
  PetscCall(MatGetType(A, &type));
  PetscCall(MatGetSize(A, &m, &n));
  PetscCall(MatGetBlockSizes(A, &rbs, &cbs));
  PetscCall(PetscObjectTypeCompareAny((PetscObject)A, &maij, MATSEQMAIJ, MATMPIMAIJ, ""));
  if (maij) {
    PetscCall(PetscPrintf(comm, "%s: %s, %d x %d, block sizes %d, %d\n", name, type, (int)m, (int)n, (int)rbs, (int)cbs));
  } else {
    PetscCall(MatGetInfo(A, MAT_GLOBAL_SUM, &info));
    PetscCall(PetscPrintf(comm, "%s: %s, %d x %d, block sizes %d, %d, %.0f entries\n", name, type, (int)m, (int)n, (int)rbs, (int)cbs, (double)info.nz_used));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Create a KSP that uses GAMG and set it up; print the hierarchy */
static PetscErrorCode CreateSolver(Mat C, const char *name, KSP *ksp)
{
  PC       pc;
  MPI_Comm comm = PetscObjectComm((PetscObject)C);

  PetscFunctionBeginUser;
  PetscCall(KSPCreate(comm, ksp));
  PetscCall(KSPSetOperators(*ksp, C, C));
  PetscCall(KSPSetType(*ksp, KSPCG));
  PetscCall(KSPGetPC(*ksp, &pc));
  PetscCall(PCSetType(pc, PCGAMG));
  PetscCall(KSPSetTolerances(*ksp, 1e-8, PETSC_CURRENT, PETSC_CURRENT, PETSC_CURRENT));
  PetscCall(KSPSetFromOptions(*ksp));
  PetscCall(PetscPrintf(comm, "%s: KSPSetUp()...\n", name));
  PetscCall(KSPSetUp(*ksp));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode ReportHierarchy(KSP ksp, const char *name)
{
  PC        pc;
  PetscInt  levels;
  PetscBool is_mg;
  MPI_Comm  comm = PetscObjectComm((PetscObject)ksp);

  PetscFunctionBeginUser;
  PetscCall(KSPGetPC(ksp, &pc));
  PetscCall(PetscObjectTypeCompareAny((PetscObject)pc, &is_mg, PCGAMG, PCMG, ""));
  if (!is_mg) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(PCMGGetLevels(pc, &levels));
  PetscCall(PetscPrintf(comm, "%s: done, %d levels, rows (block size):", name, (int)levels));
  for (PetscInt l = levels - 1; l >= 0; l--) {
    KSP      smoother;
    Mat      A;
    PetscInt m, bs;

    PetscCall(PCMGGetSmoother(pc, l, &smoother));
    PetscCall(KSPGetOperators(smoother, &A, NULL));
    PetscCall(MatGetSize(A, &m, NULL));
    PetscCall(MatGetBlockSize(A, &bs));
    PetscCall(PetscPrintf(comm, " %d (%d)", (int)m, (int)bs));
  }
  PetscCall(PetscPrintf(comm, "\n"));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv)
{
  const char *const when_names[]    = {"never", "before", "after", "When", "", NULL};
  const char *const rebuild_names[] = {"none", "reset", "new", "Rebuild", "", NULL};
  enum {
    NEVER,
    BEFORE,
    AFTER
  } when = NEVER;
  enum {
    NONE,
    RESET,
    NEW
  } rebuild = NONE;

  DM                 da, fine;
  Mat                A, C;
  KSP                ksp;
  Vec                x, b;
  PetscInt           M = 80, dof = 4, levels = 3, its, poison = 0;
  PetscReal          coupling = 100.0, norm;
  PetscBool          periodic = PETSC_TRUE, discard = PETSC_FALSE, use_ptap = PETSC_FALSE;
  PetscBool          load = PETSC_FALSE;
  char               file[PETSC_MAX_PATH_LEN] = "";
  KSPConvergedReason reason;
  MPI_Comm           comm;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  comm = PETSC_COMM_WORLD;
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-m", &M, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-dof", &dof, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-levels", &levels, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-coupling", &coupling, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-periodic", &periodic, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-discard_block_size", &discard, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-use_ptap", &use_ptap, NULL));
  PetscCall(PetscOptionsGetString(NULL, NULL, "-load", file, sizeof(file), &load));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-poison_heap", &poison, NULL));
  if (poison > 0) PetscCall(PoisonHeap(poison));
  PetscCall(PetscOptionsGetEnum(NULL, NULL, "-set_block_size", when_names, (PetscEnum *)&when, NULL));
  PetscCall(PetscOptionsGetEnum(NULL, NULL, "-rebuild", rebuild_names, (PetscEnum *)&rebuild, NULL));

  {
    DMBoundaryType boundary = periodic ? DM_BOUNDARY_PERIODIC : DM_BOUNDARY_NONE;

    PetscCall(DMDACreate2d(comm, boundary, boundary, DMDA_STENCIL_BOX, M, M, PETSC_DECIDE, PETSC_DECIDE, dof, 1, NULL, NULL, &da));
    PetscCall(DMSetFromOptions(da));
    PetscCall(DMSetUp(da));
  }

  PetscCall(DMCreateMatrix(da, &A));
  if (load) {
    PetscViewer viewer;

    PetscCall(PetscViewerBinaryOpen(comm, file, FILE_MODE_READ, &viewer));
    PetscCall(MatLoad(A, viewer));
    PetscCall(PetscViewerDestroy(&viewer));
  } else {
    PetscCall(Assemble(da, coupling, A));
  }
  PetscCall(Report("A (finest grid)", A));

  /* Galerkin coarse operators, as in PCMG */
  fine = da;
  C    = A;
  for (PetscInt l = 1; l < levels; l++) {
    DM  coarse;
    Mat P, product;

    PetscCall(DMCoarsen(fine, comm, &coarse));
    PetscCall(DMCreateInterpolation(coarse, fine, &P, NULL));
    PetscCall(Report("P", P));
    if (use_ptap) PetscCall(MatPtAP(C, P, MAT_INITIAL_MATRIX, 1.0, &product));
    else PetscCall(MatGalerkin(P, C, P, MAT_INITIAL_MATRIX, 1.0, &product));
    PetscCall(Report("C = P^T A P", product));
    PetscCall(MatDestroy(&P));
    PetscCall(MatDestroy(&C));
    PetscCall(DMDestroy(&fine));
    fine = coarse;
    C    = product;
  }
  PetscCall(DMDestroy(&fine));

  if (discard) {
    PetscCall(MatSetBlockSize(C, 1));
    PetscCall(PetscPrintf(comm, "block size of C set to 1\n"));
  }

  if (when == BEFORE) {
    PetscCall(MatSetBlockSize(C, dof));
    PetscCall(PetscPrintf(comm, "block size of C set to %d\n", (int)dof));
  }

  PetscCall(CreateSolver(C, "setup 1", &ksp));
  PetscCall(ReportHierarchy(ksp, "setup 1"));

  if (when == AFTER) {
    PetscCall(MatSetBlockSize(C, dof));
    PetscCall(PetscPrintf(comm, "block size of C set to %d\n", (int)dof));
  }

  if (rebuild == RESET) {
    PC pc;

    PetscCall(KSPGetPC(ksp, &pc));
    PetscCall(PetscPrintf(comm, "setup 2: PCReset(), KSPSetUp()...\n"));
    PetscCall(PCReset(pc));
    PetscCall(KSPSetOperators(ksp, C, C));
    PetscCall(KSPSetUp(ksp));
    PetscCall(ReportHierarchy(ksp, "setup 2"));
  } else if (rebuild == NEW) {
    PetscCall(KSPDestroy(&ksp));
    PetscCall(CreateSolver(C, "setup 2 (new KSP)", &ksp));
    PetscCall(ReportHierarchy(ksp, "setup 2 (new KSP)"));
  }

  PetscCall(MatCreateVecs(C, &x, &b));
  PetscCall(VecSet(b, 1.0));
  {
    PetscRandom random;

    /* a right hand side that is not in the span of constant vectors */
    PetscCall(PetscRandomCreate(comm, &random));
    PetscCall(VecSetRandom(b, random));
    PetscCall(PetscRandomDestroy(&random));
  }
  PetscCall(PetscPrintf(comm, "KSPSolve()...\n"));
  PetscCall(KSPSolve(ksp, b, x));
  PetscCall(KSPGetIterationNumber(ksp, &its));
  PetscCall(KSPGetConvergedReason(ksp, &reason));
  PetscCall(VecNorm(x, NORM_2, &norm));
  PetscCall(PetscPrintf(comm, "%s, %d iterations, |x| = %.10e\n", KSPConvergedReasons[reason], (int)its, (double)norm));

  PetscCall(VecDestroy(&x));
  PetscCall(VecDestroy(&b));
  PetscCall(KSPDestroy(&ksp));
  PetscCall(MatDestroy(&C));
  PetscCall(PetscFinalize());
  return 0;
}

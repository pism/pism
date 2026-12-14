static const char help[] =
  "Computes the Galerkin coarse operator C = P^T A P (MatPtAP()) of a 3D DMDA matrix with\n"
  "2 degrees of freedom per node, semi-coarsening in the first grid direction, the way\n"
  "PCMG does it with -pc_mg_galerkin.\n\n"
  "CPU:\n"
  "  mpiexec -n 2 ./petsc-ptap-two-gpus -m 100\n"
  "Two GPUs (CUDA), one rank each:\n"
  "  mpiexec -n 2 ./petsc-ptap-two-gpus -dm_mat_type aijcusparse -dm_vec_type cuda -m 300\n\n"
  "Options:\n"
  "  -m <M>    number of grid nodes in the second and the third direction (default: 100)\n"
  "  -mz <Mz>  number of grid nodes in the first direction (default: 10)\n"
  "  -cf <c>   coarsening factor in the first direction; Mz - 1 has to be divisible by it\n"
  "            (default: 3, i.e. 10 -> 4)\n"
  "  -periodic <bool>  periodic in the second and the third direction (default: true)\n\n";

/*
  A 3D DMDA with Mz x M x M nodes (the first direction is the "vertical" one: columns of
  nodes are contiguous in memory; the grid is periodic in the other two), 2 degrees of
  freedom per node, a box stencil, one process in the first direction. The
  matrix has the sparsity pattern of trilinear (Q1) elements with all components coupled:
  54 entries in a row away from the boundary. Values:

    diagonal blocks      [60, 1; 1, 60]
    off-diagonal blocks  [-1, -0.5; -0.5, -1]

  P is the interpolation from the grid coarsened in the first direction only.

  Prints sizes and numbers of entries of A, P and C, and the Frobenius norm of C (compare
  it to the one printed by a CPU run).
*/

#include <petscdmda.h>

/* MATMAIJ (the type of P on CPUs) supports neither MatGetInfo() nor MatNorm() */
static PetscErrorCode Report(const char *name, Mat A)
{
  MatType   type;
  MatInfo   info;
  PetscInt  m, n, bs;
  PetscReal norm;
  PetscBool maij;
  MPI_Comm  comm = PetscObjectComm((PetscObject)A);

  PetscFunctionBeginUser;
  PetscCall(MatGetType(A, &type));
  PetscCall(MatGetSize(A, &m, &n));
  PetscCall(MatGetBlockSize(A, &bs));
  PetscCall(PetscObjectTypeCompareAny((PetscObject)A, &maij, MATSEQMAIJ, MATMPIMAIJ, ""));
  if (maij) {
    PetscCall(PetscPrintf(comm, "%s: %s, %d x %d, block size %d\n", name, type, (int)m, (int)n, (int)bs));
  } else {
    PetscCall(MatGetInfo(A, MAT_GLOBAL_SUM, &info));
    PetscCall(MatNorm(A, NORM_FROBENIUS, &norm));
    PetscCall(PetscPrintf(comm, "%s: %s, %d x %d, block size %d, %.0f entries, Frobenius norm %.10e\n", name, type, (int)m, (int)n, (int)bs, (double)info.nz_used, (double)norm));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv)
{
  DM          dm, dm_coarse;
  Mat         A, P, C;
  PetscInt    M = 100, Mz = 10, cf = 3, zs, xs, ys, zm, xm, ym;
  PetscMPIInt size;
  PetscBool   periodic = PETSC_TRUE;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-m", &M, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-mz", &Mz, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-cf", &cf, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-periodic", &periodic, NULL));
  PetscCheck((Mz - 1) % cf == 0, PETSC_COMM_WORLD, PETSC_ERR_ARG_WRONG, "Mz - 1 = %d is not divisible by the coarsening factor %d", (int)(Mz - 1), (int)cf);
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &size));

  PetscCall(DMDACreate3d(PETSC_COMM_WORLD, DM_BOUNDARY_NONE, periodic ? DM_BOUNDARY_PERIODIC : DM_BOUNDARY_NONE, periodic ? DM_BOUNDARY_PERIODIC : DM_BOUNDARY_NONE, DMDA_STENCIL_BOX, Mz, M, M, 1, PETSC_DECIDE, PETSC_DECIDE, 2, 1, NULL, NULL, NULL, &dm));
  PetscCall(DMDASetRefinementFactor(dm, cf, 1, 1));
  PetscCall(DMSetFromOptions(dm));
  PetscCall(DMSetUp(dm));
  PetscCall(DMCoarsen(dm, PETSC_COMM_WORLD, &dm_coarse));
  PetscCall(DMCreateInterpolation(dm_coarse, dm, &P, NULL));
  PetscCall(DMCreateMatrix(dm, &A));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "grid: %d x %d x %d nodes%s, coarsening factor %d, %d MPI rank(s)\n", (int)Mz, (int)M, (int)M, periodic ? " (periodic)" : "", (int)cf, (int)size));

  PetscCall(DMDAGetCorners(dm, &zs, &xs, &ys, &zm, &xm, &ym));
  for (PetscInt j = ys; j < ys + ym; ++j) {
    for (PetscInt i = xs; i < xs + xm; ++i) {
      for (PetscInt k = zs; k < zs + zm; ++k) {
        MatStencil row[2], col[2];

        /* the first grid direction of this DMDA is "i" of MatStencil */
        for (PetscInt c = 0; c < 2; ++c) {
          row[c].i = k;
          row[c].j = i;
          row[c].k = j;
          row[c].c = c;
        }

        for (PetscInt dj = -1; dj <= 1; ++dj) {
          for (PetscInt di = -1; di <= 1; ++di) {
            for (PetscInt dk = -1; dk <= 1; ++dk) {
              const PetscInt    nk = k + dk, ni = i + di, nj = j + dj;
              const PetscScalar diagonal[4] = {60.0, 1.0, 1.0, 60.0}, off_diagonal[4] = {-1.0, -0.5, -0.5, -1.0};

              if (nk < 0 || nk >= Mz) continue;
              if (!periodic && (ni < 0 || ni >= M || nj < 0 || nj >= M)) continue;
              for (PetscInt d = 0; d < 2; ++d) {
                col[d].i = nk;
                col[d].j = ni;
                col[d].k = nj;
                col[d].c = d;
              }
              PetscCall(MatSetValuesStencil(A, 2, row, 2, col, (dk == 0 && di == 0 && dj == 0) ? diagonal : off_diagonal, INSERT_VALUES));
            }
          }
        }
      }
    }
  }
  PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));

  PetscCall(Report("A", A));
  PetscCall(Report("P", P));

  PetscCall(MatPtAP(A, P, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &C));
  PetscCall(Report("C = P^T A P", C));

  PetscCall(MatDestroy(&C));
  PetscCall(MatDestroy(&P));
  PetscCall(MatDestroy(&A));
  PetscCall(DMDestroy(&dm_coarse));
  PetscCall(DMDestroy(&dm));
  PetscCall(PetscFinalize());
  return 0;
}

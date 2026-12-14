static const char help[] =
  "Solves a block-structured system using PCPBJACOBI and reports the block size of the\n"
  "matrix and of its sequential \"diagonal block\" (MatGetDiagonalBlock()).\n\n"
  "CPU:\n"
  "  mpiexec -n 2 ./petsc-pbjacobi-block-size\n"
  "GPU (CUDA):\n"
  "  mpiexec -n 2 ./petsc-pbjacobi-block-size -dm_mat_type aijcusparse -dm_vec_type cuda\n\n"
  "Options:\n"
  "  -n <N>            number of grid nodes in each direction (default: 41)\n"
  "  -dof <d>          degrees of freedom per node, i.e. the block size (default: 4)\n"
  "  -fix_block_size   set the block size of the diagonal block before solving\n"
  "  -no_solve         report block sizes and stop\n"
  "  -pc_type etc.     the solver (default: GMRES with PCPBJACOBI)\n\n";

/*
  A 2D DMDA with `dof` degrees of freedom per node and a 5-point stencil. The matrix:

    diagonal blocks      B_ij = (4 + 0.1 ((i + 2 j) mod 5)) I + 50 w w^T,  w = (1, -1, 1, -1, ...)
    off-diagonal blocks  -I

  The rank one term makes the unknowns at a node strongly coupled, so that point-block
  Jacobi is much better than Jacobi. The right hand side is A times the vector of ones.
*/

#include <petscdmda.h>
#include <petscksp.h>

/* Print block sizes of A and of its diagonal block (minimum and maximum over ranks). */
static PetscErrorCode ReportBlockSizes(Mat A, const char *when)
{
  Mat         Ad;
  MatType     type, type_d;
  PetscInt    bs, bs_d, local[2], global[2];
  PetscMPIInt size;
  MPI_Comm    comm = PetscObjectComm((PetscObject)A);

  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_size(comm, &size));
  PetscCall(MatGetType(A, &type));
  PetscCall(MatGetBlockSize(A, &bs));
  PetscCall(MatGetDiagonalBlock(A, &Ad));
  PetscCall(MatGetType(Ad, &type_d));
  PetscCall(MatGetBlockSize(Ad, &bs_d));
  local[0] = bs_d;
  local[1] = -bs_d;
  PetscCallMPI(MPIU_Allreduce(local, global, 2, MPIU_INT, MPI_MIN, comm));
  PetscCall(PetscPrintf(comm, "%-16s A: %s, block size %d; diagonal block: %s, block size %d (min), %d (max)\n", when, type, (int)bs, type_d, (int)global[0], (int)-global[1]));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv)
{
  DM            dm;
  Mat           A;
  Vec           x, b, ones;
  KSP           ksp;
  PC            pc;
  PetscInt      N = 41, dof = 4, xs, ys, xm, ym, its;
  PetscBool     fix = PETSC_FALSE, no_solve = PETSC_FALSE;
  PetscReal     error;
  PetscScalar  *block;
  MatStencil   *row;
  KSPConvergedReason reason;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-n", &N, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-dof", &dof, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-fix_block_size", &fix, NULL));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-no_solve", &no_solve, NULL));

  PetscCall(DMDACreate2d(PETSC_COMM_WORLD, DM_BOUNDARY_NONE, DM_BOUNDARY_NONE, DMDA_STENCIL_STAR, N, N, PETSC_DECIDE, PETSC_DECIDE, dof, 1, NULL, NULL, &dm));
  PetscCall(DMSetFromOptions(dm));
  PetscCall(DMSetUp(dm));
  PetscCall(DMCreateMatrix(dm, &A));
  PetscCall(ReportBlockSizes(A, "DMCreateMatrix:"));

  PetscCall(PetscMalloc2(dof * dof, &block, dof, &row));
  PetscCall(DMDAGetCorners(dm, &xs, &ys, NULL, &xm, &ym, NULL));
  for (PetscInt j = ys; j < ys + ym; ++j) {
    for (PetscInt i = xs; i < xs + xm; ++i) {
      const PetscInt di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};

      for (PetscInt c = 0; c < dof; ++c) {
        row[c].i = i;
        row[c].j = j;
        row[c].k = 0;
        row[c].c = c;
      }

      /* the diagonal block */
      for (PetscInt c = 0; c < dof; ++c) {
        for (PetscInt d = 0; d < dof; ++d) {
          block[c * dof + d] = 50.0 * ((c + d) % 2 == 0 ? 1.0 : -1.0);
          if (c == d) block[c * dof + d] += 4.0 + 0.1 * (PetscReal)((i + 2 * j) % 5);
        }
      }
      PetscCall(MatSetValuesStencil(A, dof, row, dof, row, block, INSERT_VALUES));

      /* neighbors */
      for (PetscInt k = 0; k < 4; ++k) {
        const PetscInt ni = i + di[k], nj = j + dj[k];

        if (ni < 0 || ni >= N || nj < 0 || nj >= N) continue;
        for (PetscInt c = 0; c < dof; ++c) {
          MatStencil  col = row[c];
          PetscScalar v   = -1.0;

          col.i = ni;
          col.j = nj;
          PetscCall(MatSetValuesStencil(A, 1, &row[c], 1, &col, &v, INSERT_VALUES));
        }
      }
    }
  }
  PetscCall(PetscFree2(block, row));
  PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  PetscCall(ReportBlockSizes(A, "assembled:"));

  if (fix) {
    Mat Ad;

    PetscCall(MatGetDiagonalBlock(A, &Ad));
    PetscCall(MatSetBlockSize(Ad, dof));
    PetscCall(ReportBlockSizes(A, "-fix_block_size:"));
  }

  if (!no_solve) {
    PetscCall(DMCreateGlobalVector(dm, &x));
    PetscCall(VecDuplicate(x, &b));
    PetscCall(VecDuplicate(x, &ones));
    PetscCall(VecSet(ones, 1.0));
    PetscCall(MatMult(A, ones, b));

    PetscCall(KSPCreate(PETSC_COMM_WORLD, &ksp));
    PetscCall(KSPSetOperators(ksp, A, A));
    PetscCall(KSPSetTolerances(ksp, 1e-10, PETSC_CURRENT, PETSC_CURRENT, 2000));
    PetscCall(KSPGetPC(ksp, &pc));
    PetscCall(PCSetType(pc, PCPBJACOBI));
    PetscCall(KSPSetFromOptions(ksp));
    PetscCall(KSPSolve(ksp, b, x));
    PetscCall(KSPGetIterationNumber(ksp, &its));
    PetscCall(KSPGetConvergedReason(ksp, &reason));
    PetscCall(VecAXPY(x, -1.0, ones));
    PetscCall(VecNorm(x, NORM_INFINITY, &error));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "solve:           %s, %d iterations, max |x - 1| = %g\n", KSPConvergedReasons[reason], (int)its, (double)error));

    PetscCall(KSPDestroy(&ksp));
    PetscCall(VecDestroy(&ones));
    PetscCall(VecDestroy(&b));
    PetscCall(VecDestroy(&x));
  }

  PetscCall(MatDestroy(&A));
  PetscCall(DMDestroy(&dm));
  PetscCall(PetscFinalize());
  return 0;
}

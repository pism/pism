# DRAFT for https://gitlab.com/petsc/petsc/-/issues — not submitted

The failure was seen in the application on GPUs (2026-12-14); the cause below comes from
the application's output and from the source (v3.26.2). The standalone reproducer
(`petsc-pbjacobi-block-size.c`) was run on CPUs only: run it on the GPU before filing
and replace the "NOT RUN YET" paragraph.

**Title:** PCPBJACOBI with MPIAIJCUSPARSE: the diagonal block has block size 1, PCSetUp_PBJacobi_CUDA() reads past the end of the inverse block diagonal (SEGV or wrong preconditioner)

## Summary

PETSc 3.26.2 (conda-forge build with CUDA 13), 2 MPI ranks, NVIDIA L40S. A matrix
created by `DMCreateMatrix()` for a 2D DMDA with 4 degrees of freedom per node and
`-dm_mat_type aijcusparse`:

- on 1 rank (SEQAIJCUSPARSE) PCPBJACOBI works;
- on 2 ranks (MPIAIJCUSPARSE) PCPBJACOBI crashes in its setup, or does not crash and
  gives a preconditioner that is wrong. Seen in the application's tests: linear solves
  that need more iterations (111 instead of 72), a linear solve that does not converge
  in 10000 iterations, a Newton solve that stops at a wrong solution;
- on 2 ranks on CPUs (MPIAIJ) it works.

It is the same with PCPBJACOBI as the only preconditioner and as the smoother of PCGAMG
or PCMG (`-mg_levels_pc_type pbjacobi`).

The crash (`gdb`, 2 ranks, `-pc_type pbjacobi`):

```
Thread 1 received signal SIGSEGV, Segmentation fault.
#8  cuMemcpyHtoD_v2 () from /lib64/libcuda.so.1
#11 cudaMemcpy () from .../lib/libcudart.so.13
#12 PCSetUp_PBJacobi_CUDA () from .../lib/libpetsc.so.3.26
#13 PCSetUp_PBJacobi () from .../lib/libpetsc.so.3.26
#14 PCSetUp () from .../lib/libpetsc.so.3.26
#15 KSPSetUp () from .../lib/libpetsc.so.3.26
```

## Cause

The parallel matrix has block size 4, its sequential diagonal block has block size 1.
`-ksp_view` with `-pc_type bjacobi -sub_pc_type pbjacobi` (which does not crash) shows
both:

```
    PC Object: (sub_) 1 MPI process
      type: pbjacobi
        point-block size 1
      linear system matrix, which is also used to construct the preconditioner:
        type: seqaijcusparse
        rows=3444, cols=3444
  ...
  linear system matrix, which is also used to construct the preconditioner:
    type: mpiaijcusparse
    rows=6724, cols=6724, bs=4
```

With MPIAIJ the same view prints "rows=3444, cols=3444, bs=4" for the sub-matrix. (This
solve takes 89 iterations on the GPU, exactly as many as with `-pc_type jacobi`, and 22
on CPUs.)

`PCSetUp_PBJacobi_Host()` gets the inverse blocks and the block size from different
matrices (`src/ksp/pc/impls/pbjacobi/pbjacobi.c`, v3.26.2):

```c
  PetscCall(MatInvertBlockDiagonal(A, &jac->diag));
  ...
  PetscCall(MatGetBlockSize(A, &jac->bs));
  PetscCall(MatGetLocalSize(A, &nlocal, NULL));
  jac->mbs = nlocal / jac->bs;
```

`A` is the parallel matrix, so `jac->bs` is 4. `MatInvertBlockDiagonal_MPIAIJ()` passes
the request to the diagonal block,

```c
  PetscCall(MatInvertBlockDiagonal(a->A, values));
```

and `MatInvertBlockDiagonal_SeqAIJ()` uses the block size of that matrix
(`bs = A->rmap->bs, mbs = A->rmap->n / bs`; it allocates `bs * bs * mbs` values). With
block size 1 this is an array of `nlocal` reciprocals of diagonal entries.
`PCSetUp_PBJacobi_CUDA()` then copies

```c
  size = sizeof(PetscScalar) * jac->bs * jac->bs * jac->mbs;
  ...
  PetscCallCUDAVoid(cudaMemcpy(jac->spptr, jac->diag, size, cudaMemcpyHostToDevice));
```

i.e. `4 * nlocal` values from an array that has `nlocal`: it reads `3 * nlocal` values
past its end, and the preconditioner uses whatever was there as 4 x 4 blocks.

So there are two problems:

1. The diagonal (and, presumably, the off-diagonal) block of an MPIAIJCUSPARSE matrix
   does not get the block size of the parallel matrix.
   `MatMPIAIJSetPreallocation_MPIAIJ()` calls `MatSetBlockSizesFromMats(b->A, B, B)`
   (and the same for `b->B`); `MatMPIAIJSetPreallocation_MPIAIJCUSPARSE()` and
   `MatSetPreallocationCOO_MPIAIJCUSPARSE()` call
   `MatMPIAIJCUSPARSE_CUPM_t::SetPreallocation()` and `...::SetPreallocationCOO()`
   instead. I did not read these (and do not know if this is where the block size is
   lost): the first line of the reproducer's output says whether it is lost at creation
   or later.
2. `PCSetUp_PBJacobi_Host()` trusts that the two block sizes agree. A check (or taking
   the block size from the matrix that computed the inverse) would turn memory
   corruption into an error message. PCPBJACOBI on the host has the same problem if the
   block sizes ever disagree.

Unrelated to the failure, seen while reading: `PCSetUp_PBJacobi_CUDA()` allocates the
device array once (`if (!jac->spptr) cudaMalloc(&jac->spptr, size)`), so a later setup
with a bigger matrix or block size would copy into an array that is too small.

## Reproducer

`petsc-pbjacobi-block-size.c` (attached): a 2D DMDA with 4 degrees of freedom per node,
a matrix with strongly coupled 4 x 4 diagonal blocks (so that point-block Jacobi needs
half as many iterations as Jacobi), GMRES with PCPBJACOBI. It prints the block sizes of
the matrix and of `MatGetDiagonalBlock()` (minimum and maximum over ranks).
`-fix_block_size` calls `MatSetBlockSize()` on the diagonal block before the solve.

```bash
mpicc -o petsc-pbjacobi-block-size petsc-pbjacobi-block-size.c $(pkg-config --cflags --libs PETSc) -lm
gpu="-dm_mat_type aijcusparse -dm_vec_type cuda"
mpiexec -n 2 ./petsc-pbjacobi-block-size
mpiexec -n 1 ./petsc-pbjacobi-block-size $gpu
mpiexec -n 2 ./petsc-pbjacobi-block-size $gpu -no_solve
mpiexec -n 2 ./petsc-pbjacobi-block-size $gpu -pc_type jacobi
mpiexec -n 2 ./petsc-pbjacobi-block-size $gpu -fix_block_size
mpiexec -n 2 ./petsc-pbjacobi-block-size $gpu
```

On CPUs (2 ranks; PETSc 3.26.2, macOS):

```
DMCreateMatrix:  A: mpiaij, block size 4; diagonal block: seqaij, block size 4 (min), 4 (max)
assembled:       A: mpiaij, block size 4; diagonal block: seqaij, block size 4 (min), 4 (max)
solve:           CONVERGED_RTOL, 71 iterations, max |x - 1| = 2.62404e-10
```

and 140 iterations with `-pc_type jacobi`.

On GPUs: NOT RUN YET. Expected if the analysis above is right: 71 iterations on 1 rank;
on 2 ranks "diagonal block: seqaijcusparse, block size 1", 140 iterations with
`-pc_type jacobi`, 71 iterations with `-fix_block_size`, and a crash or a wrong
iteration count in the last command.

## Workarounds

- Possibly `MatSetBlockSize()` on the matrix returned by `MatGetDiagonalBlock()` (this
  is what `-fix_block_size` tests; not tried on a GPU yet).
- The application uses its own point-block Jacobi (the inverse blocks stored as a
  block-diagonal AIJCUSPARSE matrix and applied using `MatMult()`), which takes the
  block size from the parallel matrix.

## Before filing

- Run the reproducer on the GPU (commands above) and replace the "NOT RUN YET"
  paragraph with its output.
- Read `MatMPIAIJCUSPARSE_CUPM_t::SetPreallocation()` and `SetPreallocationCOO()` to see
  if block sizes of the two sequential matrices are set there.
- Search the PETSc issues and merge requests for `PCSetUp_PBJacobi_CUDA`, `pbjacobi`
  with `cusparse`, and `MatInvertBlockDiagonal` (not done yet), and check PETSc `main`.
- SEQAIJKOKKOS/MPIAIJKOKKOS use the same host setup (`PCSetUp_PBJacobi_Kokkos()`); not
  tested.

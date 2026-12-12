# DRAFT for https://gitlab.com/petsc/petsc/-/issues — not submitted

The reproducer was run on the GPU (2026-12-11) and confirms both the problem and the
explanation: `P` is converted to SEQAIJCUSPARSE and has block size 1.

**Title:** SEQAIJCUSPARSE: Galerkin coarse operators of PCMG on a DMDA with dof > 1 have block size 1 (MatConvert_SeqMAIJ_SeqAIJ does not set block sizes?)

## Summary

PETSc 3.26.2, one MPI rank, a DMDA with 2 degrees of freedom per node, `-dm_mat_type
aijcusparse -dm_vec_type cuda`, PCMG with `-pc_mg_galerkin both`. Coarse-level operators
have block size 1. With `-dm_mat_type aij` they have block size 2.

Nothing fails, but PCGAMG on the coarsest level then treats the two components as
unrelated unknowns: it builds a hierarchy with half the rows, and the outer solver needs
4 to 12 times more iterations (179 instead of 43, and 906 instead of 77 on a larger
grid). Removing the block size from the coarse operators in a CPU run reproduces these
iteration counts exactly, and setting the block size by hand in the GPU run restores the
CPU ones.

## Observed

`-ksp_view` of the coarse-level operators, CPU:

```
type: seqaij
rows=40000, cols=40000, bs=2
```

GPU:

```
type: seqaijcusparse
rows=40000, cols=40000
```

and the GAMG hierarchy built on it has 743 / 123 / 11 rows on the GPU instead of
1512 / 248 / 22.

`-matptap_backend_cpu` does not change this.

## Reproducer

`petsc-coo-galerkin.c` (attached): a 1D DMDA with 2 degrees of freedom, a block
tridiagonal matrix, `P` from `DMCreateInterpolation()`, `C = P^T A P` using `MatPtAP()`.
It prints types and block sizes of `A`, `P` and `C` for the types selected on the command
line and for a MATAIJ reference.

```
mpicc -o petsc-coo-galerkin petsc-coo-galerkin.c $(pkg-config --cflags --libs PETSc) -lm
./petsc-coo-galerkin
./petsc-coo-galerkin -dm_mat_type aijcusparse -dm_vec_type cuda
```

On a CPU (PETSc 3.26.2):

```
test      A            type seqaij           size   130 x   130, block sizes 2, 2
test      P            type seqmaij          size   130 x    66, block sizes 2, 2
test      C = P^T A P  type seqaij           size    66 x    66, block sizes 2, 2
```

On the GPU (RTX 3090, PETSc 3.26.2 from conda-forge, CUDA 13.0), with `-sync_host` (see
the other report for why):

```
test      A            type seqaijcusparse   size   130 x   130, block sizes 2, 2
test      P            type seqaijcusparse   size   130 x    66, block sizes 1, 1
test      C = P^T A P  type seqaijcusparse   size    66 x    66, block sizes 1, 1
reference A            type seqaij           size   130 x   130, block sizes 2, 2
reference P            type seqmaij          size   130 x    66, block sizes 2, 2
reference C = P^T A P  type seqaij           size    66 x    66, block sizes 2, 2
...
  PCMG    coarse op.   type seqaijcusparse   size    66 x    66, block sizes 1, 1
...
  PCMG    coarse op.   type seqaij           size    66 x    66, block sizes 2, 2
```

So the interpolation matrix itself loses the block size: it is a MAIJ matrix (block
sizes 2, 2) on the CPU and a SEQAIJCUSPARSE matrix with block sizes 1, 1 on the GPU.

## Cause (from reading the source, v3.26.2)

- `DMCreateInterpolation()` for a DMDA with dof > 1 returns a MAIJ matrix. On a CPU the
  product is computed by `MatPtAPSymbolic_SeqAIJ_SeqMAIJ()`, which calls
  `MatSetBlockSize(C, pp->dof)`.
- `MatCreateMAIJ()` converts the result to the type of `A` if `A` is a CUDA (or Kokkos)
  AIJ matrix, using `MatConvert_SeqMAIJ_SeqAIJ()`. This function creates the new matrix
  with `MatCreate()`, `MatSetSizes()`, `MatSetType()` and `MatSeqAIJSetPreallocation()`
  and does not set block sizes. Its parallel counterpart `MatConvert_MPIMAIJ_MPIAIJ()`
  does call `MatSetBlockSize(B, dof)`.
- So `P` is a SEQAIJCUSPARSE matrix with column block size 1 (as the output above
  shows), and `MatProductSymbolic()` sets block sizes of a PtAP product only
  `if (B->cmap->bs > 1)`.

A fix could be one line in `MatConvert_SeqMAIJ_SeqAIJ()` (`MatSetBlockSizes(B, dof,
dof)`). SEQAIJKOKKOS probably is affected in the same way (not tested).

## Workaround

After `KSPSetUp()`, call `MatSetBlockSize()` on the operators of coarse levels and
rebuild the coarse solver.

## Related

!8098 ("aijkokkos: setting block sizes for product of PtAP, etc to aijkokkos and
cusparse") and !8143 ("propagates mat blocksize in PtAP") made products propagate block
sizes; they cannot help if `P` itself has lost its block size. I did not find a report of
this (searched issues and merge requests for `cusparse block size`, `PtAP block size`,
`MatPtAP cusparse`, `MatProduct block size`, `aijcusparse bs`).

## Notes for us before submitting

- Attach `petsc-coo-galerkin.c`.
- We have not checked a newer PETSc (`main`).
- Whether 2 ranks (MPIAIJCUSPARSE) are affected is not known: our 2-rank GPU tests ran
  with the workaround switched on.
- MR numbers above come from an automated search of GitLab; check them before citing.

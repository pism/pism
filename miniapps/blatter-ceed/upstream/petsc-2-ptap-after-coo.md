# DRAFT for https://gitlab.com/petsc/petsc/-/issues — not submitted

The reproducer shows the problem on the GPU (2026-12-11); the output below is from that
run. Read #2018 first: it may be the same problem, in which case this should be a
comment there.

**Title:** SEQAIJCUSPARSE: MatPtAP() with MAT_INITIAL_MATRIX returns a zero matrix if A was filled using MatSetValuesCOO()

## Summary

PETSc 3.26.2 (conda-forge build with CUDA 13.0), one MPI rank, RTX 3090. `A` is a
SEQAIJCUSPARSE matrix from `DMCreateMatrix()` on a DMDA with 2 degrees of freedom per
node, filled using `MatSetPreallocationCOO()` and `MatSetValuesCOO()`. `P` comes from
`DMCreateInterpolation()`. Then

```c
MatPtAP(A, P, MAT_INITIAL_MATRIX, 2.0, &C);
```

returns a matrix of zeros (Frobenius norm 0). `A` itself is right (`MatNorm()`,
`MatGetDiagonal()` and `MatMult()` agree with a MATAIJ reference).

- It does not matter whether the values passed to `MatSetValuesCOO()` are in host or in
  device memory.
- `MatPtAP()` with `MAT_REUSE_MATRIX`, after the next `MatSetValuesCOO()`, gives the
  right result.
- With `A` filled using `MatSetValues()` the result is right.
- Requesting read access to the host array of `A` before the product makes it right:

  ```c
  MatSeqAIJGetArrayRead(A, &a);
  MatSeqAIJRestoreArrayRead(A, &a);
  ```

So it looks like the first product uses the host copy of `A`, which was never set.

The effect in practice: PCMG with `-pc_mg_galerkin` builds its coarse operators this
way, so the first time a multigrid preconditioner is set up its coarse operators are
zero. In a Newton solve the first linear solve then needs many more iterations or does
not converge (in our application: 119 instead of 20 KSP iterations in one nonlinear
solve, no convergence in 10000 iterations in another).

## Reproducer

`petsc-coo-galerkin.c` (attached): a 1D DMDA with 2 degrees of freedom, a block
tridiagonal matrix assembled twice (with different values), `C = P^T A P`. Everything
is compared to the same objects built using MATAIJ.

```
mpicc -o petsc-coo-galerkin petsc-coo-galerkin.c $(pkg-config --cflags --libs PETSc) -lm
./petsc-coo-galerkin -dm_mat_type aijcusparse -dm_vec_type cuda               # wrong
./petsc-coo-galerkin -dm_mat_type aijcusparse -dm_vec_type cuda -host_values  # wrong
./petsc-coo-galerkin -dm_mat_type aijcusparse -dm_vec_type cuda -sync_host    # right
./petsc-coo-galerkin -dm_mat_type aijcusparse -dm_vec_type cuda -use_setvalues
```

Output of the first command (the second one prints the same numbers):

```
test      values passed to MatSetValuesCOO() are in device memory
reference values passed to MatSetValuesCOO() are in host memory
test      A            type seqaijcusparse   size   130 x   130, block sizes 2, 2
test      P            type seqaijcusparse   size   130 x    66, block sizes 1, 1
test      C = P^T A P  type seqaijcusparse   size    66 x    66, block sizes 1, 1
reference A            type seqaij           size   130 x   130, block sizes 2, 2
reference P            type seqmaij          size   130 x    66, block sizes 2, 2
reference C = P^T A P  type seqaij           size    66 x    66, block sizes 2, 2
assembly 0 (MatPtAP with MAT_INITIAL_MATRIX): test versus reference
  Frobenius norms: A 41.6113 (reference: 41.6113), C 0. (reference: 25.0719)
  diagonal of A                relative difference 0.000e+00
  A x                          relative difference 1.523e-16
  diagonal of C                relative difference 1.000e+00 <=== DIFFERENT
  C x                          relative difference 1.000e+00 <=== DIFFERENT
assembly 1 (MatPtAP with MAT_REUSE_MATRIX): test versus reference
  Frobenius norms: A 52.9254 (reference: 52.9254), C 37.2532 (reference: 37.2532)
  diagonal of A                relative difference 0.000e+00
  A x                          relative difference 1.820e-16
  diagonal of C                relative difference 1.558e-16
  C x                          relative difference 1.148e-16
```

With `-sync_host` and with `-use_setvalues`, assembly 0:

```
  Frobenius norms: A 41.6113 (reference: 41.6113), C 25.0719 (reference: 25.0719)
  diagonal of C                relative difference 1.200e-16
  C x                          relative difference 1.909e-16
```

(The block sizes of `P` and `C` are the subject of a separate report.)

## Notes

- In this setup `P` is a SEQAIJCUSPARSE matrix (converted from MAIJ by
  `MatCreateMAIJ()`), so according to `MatProductSetFromOptions_SeqAIJCUSPARSE()` the
  product is computed by `MatProductSymbolic_ABC_Basic()`.
- #2018 ("CUDA: deadlock in cusparseSpGEMM_compute from MatProductSymbolic_ABC_Basic")
  describes an intermediate product with a wrong offload mask in the same routine, so
  that out-of-date host data is used. This may be the same problem.
- MPIAIJCUSPARSE (2 ranks) was not affected in our application (the reproducer was not
  run on 2 ranks on the GPU).

## Also if A is a product itself (2026-12-14)

The same happens without COO assembly if `A` is the result of a `MatPtAP()`, i.e. another
matrix whose values exist on the GPU only. `petsc-gamg-rebuild.c -use_ptap` (L40S, PETSc
3.26.2) computes `C1 = P1^T A P1` and `C2 = P2^T C1 P2` with `A` filled using
`MatSetValuesStencil()`: `C1` is right, `C2` is a matrix of zeros (CG with Jacobi stops
with `DIVERGED_INDEFINITE_MAT`, GAMG with "Computed maximum singular value as zero" in
`PCGAMGOptimizeProlongator_AGG()`). With `MatGalerkin()` instead of `MatPtAP()`, which is
what PCMG calls, `C2` is right and the solve gives the CPU's result. Presumably this is
because `MatGalerkin()` looks for zero rows of its result, which reads the values on the
host and so copies them from the GPU (from memory of the source; not checked). So the
title should probably say "if the values of A are on the GPU only", and PCMG is protected
from this case by accident.

## Workaround

`MatSeqAIJGetArrayRead()` / `MatSeqAIJRestoreArrayRead()` after each `MatSetValuesCOO()`.

## Notes for us before submitting

- Open #2018 and decide: new issue or a comment there. Its number and summary come from
  an automated search of GitLab.
- We have not checked a newer PETSc (`main`).
- Attach `petsc-coo-galerkin.c`.
- Not in the report because we cannot explain it: in the mini-app, with Chebyshev
  smoothing and `-bp_mg_levels_pc_type none`, the workaround made almost no difference
  (97 KSP iterations with it, 94 without).

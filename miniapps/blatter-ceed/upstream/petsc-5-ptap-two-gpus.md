# DRAFT for https://gitlab.com/petsc/petsc/-/issues — not submitted

The reproducer shows the problem on two GPUs (2026-12-14); its output is below. The
cause is not known.

**Title:** MPIAIJCUSPARSE: MatPtAP() fails with CUSPARSE_STATUS_INSUFFICIENT_RESOURCES on 2 ranks (2 GPUs) while most of the GPU memory is free

## Summary

PETSc 3.26.2 (conda-forge build with CUDA), 2 MPI ranks, one NVIDIA L40S (46 GB) per
rank, `-use_gpu_aware_mpi 0`. PCMG with Galerkin coarse operators
(`-pc_mg_galerkin both`) on a 3D DMDA with 2 degrees of freedom per node,
semi-coarsening in one direction (10 -> 4 -> 2 nodes), matrices of the type
MPIAIJCUSPARSE with the sparsity pattern of trilinear elements (about 50 entries in a
row).

The first `MatPtAP()` of the setup fails on both ranks:

```
[1]PETSC ERROR: GPU error
[1]PETSC ERROR: cuSPARSE errorcode 11 (CUSPARSE_STATUS_INSUFFICIENT_RESOURCES) : insufficient resources
[1]PETSC ERROR: #1 MatProductSymbolic_SeqAIJCUSPARSE_SeqAIJCUSPARSE() at .../src/mat/impls/aij/seq/seqcusparse/aijcusparse.cu:2217
[1]PETSC ERROR: #2 MatProductSymbolic_MPIAIJBACKEND() at .../src/mat/impls/aij/mpi/mpiaij.c:7419
[1]PETSC ERROR: #3 MatProductSymbolic() at .../src/mat/interface/matproduct.c:837
[1]PETSC ERROR: #4 MatPtAP() at .../src/mat/interface/matrix.c:10614
[1]PETSC ERROR: #5 MatGalerkin() at .../src/mat/interface/matrix.c:11665
[1]PETSC ERROR: #6 PCSetUp_MG() at .../src/ksp/pc/impls/mg/mg.c:1075
[1]PETSC ERROR: #7 PCSetUp() at .../src/ksp/pc/interface/precon.c:1041
[1]PETSC ERROR: #8 KSPSetUp() at .../src/ksp/ksp/interface/itfunc.c:432
```

| grid (nodes) | unknowns | 1 rank, 1 GPU | 2 ranks, 2 GPUs |
|---|---|---|---|
| 10 x 100 x 100 | 200,000 | works | works |
| 10 x 200 x 200 | 800,000 | works (peak 13 GB) | works |
| 10 x 300 x 300 | 1,800,000 | works (peak 29 GB) | fails |
| 10 x 400 x 400 | 3,200,000 | out of memory (expected) | fails |

Memory in use when the 2-rank runs fail (peak of `nvidia-smi`'s `memory.used`, sampled
once per second): 11.2 GB and 4.3 GB at 300 x 300, 10.6 GB and 10.1 GB at 400 x 400, of
46 GB on each card. So the cards are not full, and the same problem fits on one card.

## Where it fails

`MatProductSymbolic_MPIAIJBACKEND()` computes a PtAP product of parallel matrices as
three sequential products:

1. `P_loc^T A_diag P_loc` (PtAP, computed by `MatProductSymbolic_ABC_Basic()`),
2. `A_off P_oth` (AB),
3. `P_loc^T (A_off P_oth)` (AtB),

where `P_loc` is the merged local part of `P` and `P_oth` holds the rows of `P` owned by
other ranks. The stack trace above has `MatProductSymbolic_SeqAIJCUSPARSE_SeqAIJCUSPARSE()`
directly below `MatProductSymbolic_MPIAIJBACKEND()`, so it is the second or the third
product and not the first; `mpiaij.c:7419` should say which (I believe it is the third;
check the line before filing). `aijcusparse.cu:2217` is a `cusparseSpGEMM_compute()`
call (the second of the two, i.e. the one that computes, I believe; check as well).

Both products are small compared to the first one: only rows of nodes next to the other
rank's subdomain are not empty in `A_off` (12,000 of 900,000 local rows at 300 x 300).
The first product, which needs the big work buffers, has succeeded at this point.

`-matptap_backend_pothbind` (bind `P_oth` to the CPU) is accepted and does not change
the result: the same error at the same two lines.

## What I do not know

- The cause. Things that are special about these two products: `A_off` and
  `A_off P_oth` have very few non-empty rows (PETSc uses compressed row storage for
  such matrices; see the `MatAXPY()` report for another problem with that on GPUs), and
  the third product uses an explicit transpose of `P_loc`
  (`MatSeqAIJCUSPARSEFormExplicitTranspose()`).
- Whether cuSPARSE reports a true lack of memory (a work buffer estimate far bigger
  than 35 GB) or an internal limit. `-info :mat` prints the buffer sizes ("Buffer sizes
  for type ..."); the output of a failing run would answer this.
- Whether PETSc `main` behaves the same way.

## Reproducer

`petsc-ptap-two-gpus.c` (attached): a DMDA like the one described above, a matrix with
the same sparsity pattern (constant values), `DMCreateInterpolation()` and one
`MatPtAP()`. At 10 x 200 x 200 it gives 800,000 rows and 40,320,000 entries in `A` and
320,000 rows and 14,400,000 entries in `C`: the sizes reported by the application.

```bash
mpicc -o petsc-ptap-two-gpus petsc-ptap-two-gpus.c $(pkg-config --cflags --libs PETSc) -lm
mpiexec -n 2 ./petsc-ptap-two-gpus -m 200
mpiexec -n 2 ./petsc-ptap-two-gpus -m 200 -dm_mat_type aijcusparse -dm_vec_type cuda -use_gpu_aware_mpi 0
mpiexec -n 2 ./petsc-ptap-two-gpus -m 300 -dm_mat_type aijcusparse -dm_vec_type cuda -use_gpu_aware_mpi 0
```

On CPUs (2 ranks; PETSc 3.26.2, macOS):

```
grid: 10 x 200 x 200 nodes (periodic), coarsening factor 3, 2 MPI rank(s)
A: mpiaij, 800000 x 800000, block size 2, 40320000 entries, Frobenius norm 5.3898051913e+04
P: mpimaij, 800000 x 320000, block size 2
C = P^T A P: mpiaij, 320000 x 320000, block size 2, 14400000 entries, Frobenius norm 6.4494612654e+04
```

On GPUs (PETSc 3.26.2 with CUDA 13, Open MPI, two NVIDIA L40S): 2 ranks at 200 x 200
work, 1 rank at 300 x 300 works (`mpiexec -n 1`, the same options), 2 ranks at
300 x 300 fail:

```
#### 2 ranks, -m 200
grid: 10 x 200 x 200 nodes (periodic), coarsening factor 3, 2 MPI rank(s)
A: mpiaijcusparse, 800000 x 800000, block size 2, 40320000 entries, Frobenius norm 5.3898051913e+04
P: mpiaijcusparse, 800000 x 320000, block size 2, 1280000 entries, Frobenius norm 7.6594168621e+02
C = P^T A P: mpiaijcusparse, 320000 x 320000, block size 2, 14400000 entries, Frobenius norm 6.4494612654e+04
#### 1 rank, -m 300
grid: 10 x 300 x 300 nodes (periodic), coarsening factor 3, 1 MPI rank(s)
A: seqaijcusparse, 1800000 x 1800000, block size 2, 90720000 entries, Frobenius norm 8.0847077869e+04
P: seqaijcusparse, 1800000 x 720000, block size 1, 2880000 entries, Frobenius norm 1.1489125293e+03
C = P^T A P: seqaijcusparse, 720000 x 720000, block size 1, 32400000 entries, Frobenius norm 9.6741918985e+04
#### 2 ranks, -m 300
grid: 10 x 300 x 300 nodes (periodic), coarsening factor 3, 2 MPI rank(s)
A: mpiaijcusparse, 1800000 x 1800000, block size 2, 90720000 entries, Frobenius norm 8.0847077869e+04
P: mpiaijcusparse, 1800000 x 720000, block size 2, 2880000 entries, Frobenius norm 1.1489125293e+03
[0]PETSC ERROR: GPU error
[0]PETSC ERROR: cuSPARSE errorcode 11 (CUSPARSE_STATUS_INSUFFICIENT_RESOURCES) : insufficient resources
[0]PETSC ERROR: #1 MatProductSymbolic_SeqAIJCUSPARSE_SeqAIJCUSPARSE() at .../src/mat/impls/aij/seq/seqcusparse/aijcusparse.cu:2217
[0]PETSC ERROR: #2 MatProductSymbolic_MPIAIJBACKEND() at .../src/mat/impls/aij/mpi/mpiaij.c:7419
[0]PETSC ERROR: #3 MatProductSymbolic() at .../src/mat/interface/matproduct.c:837
[0]PETSC ERROR: #4 MatPtAP() at .../src/mat/interface/matrix.c:10614
[0]PETSC ERROR: #5 main() at petsc-ptap-two-gpus.c:126
```

(The block size 1 of `P` and `C` on one rank is the subject of another report.)

## Workaround

None for the product itself (`-matptap_backend_cpu` computes it on the CPU, in every
nonlinear iteration). The application avoids it by assembling coarse operators on the
coarse grids instead of using Galerkin products.

## Before filing

- Optional, to narrow it down: a failing run with `-info :mat` (buffer sizes of the
  products that succeed), `-periodic 0`, and sizes between 200 and 300.
- Check the two source lines named above against the v3.26.2 tag.
- Search the PETSc issues for `CUSPARSE_STATUS_INSUFFICIENT_RESOURCES` and
  `MatProductSymbolic_MPIAIJBACKEND` (not done yet).
- Try PETSc `main` if a build is available.

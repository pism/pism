# DRAFT for https://gitlab.com/petsc/petsc/-/issues — not submitted

The reproducer shows the problem on the GPU (2026-12-12); the output below is from that
run.

**Title:** SEQAIJCUSPARSE: MatAXPY() with SUBSET_NONZERO_PATTERN reads out of bounds if X uses compressed row storage (cudaErrorIllegalAddress in PCGAMG)

## Summary

PETSc 3.26.2 (conda-forge build with CUDA 13.0), one MPI rank, RTX 3090. PCGAMG on a
SEQAIJCUSPARSE matrix fails during setup:

```
[0]PETSC ERROR: GPU error
[0]PETSC ERROR: cuda error 700 (cudaErrorIllegalAddress) : an illegal memory access was encountered
[0]PETSC ERROR: #1 endTimer() at .../src/sys/objects/device/impls/cupm/cuda/../cupmcontext.hpp:422
[0]PETSC ERROR: #2 PetscDeviceContextEndTimer_Internal() at .../include/petsc/private/deviceimpl.h:349
[0]PETSC ERROR: #3 PetscLogGpuTimeEnd() at .../src/sys/logging/plog.c:2472
[0]PETSC ERROR: #4 MatAXPY_SeqAIJCUSPARSE() at .../src/mat/impls/aij/seq/seqcusparse/aijcusparse.cu:2723
[0]PETSC ERROR: #5 MatAXPY() at .../src/mat/utils/axpy.c:160
[0]PETSC ERROR: #6 MatAYPX() at .../src/mat/utils/axpy.c:466
[0]PETSC ERROR: #7 PCGAMGOptimizeProlongator_AGG() at .../src/ksp/pc/impls/gamg/agg.c:2188
[0]PETSC ERROR: #8 PCSetUp_GAMG() at .../src/ksp/pc/impls/gamg/gamg.c:746
```

(with `-log_view -log_view_gpu_time`, so the error is reported by the call that caused
it). This is the smoothing of the prolongator:

```c
PetscCall(MatAYPX(tMat, alpha, Prol, SUBSET_NONZERO_PATTERN));
```

The matrix has many rows that contain a diagonal entry only (about a third of the
unknowns: boundary conditions eliminated by putting 1 on the diagonal). GAMG carries
these to its second level as unknowns that are not coupled to anything, and the next
prolongator has no entries in their rows: on a CPU `-info :mat` reports

```
MatCheckCompressedRow(): Found the ratio (num_zerorows 28492)/(num_localrows 32464) > 0.6. Use CompressedRow routines.
```

for it. The same solver setup works

- with a matrix that has no such rows (no matrix uses compressed row storage then),
- with `-pc_gamg_agg_nsmooths 0`,
- on 2 ranks (MPIAIJCUSPARSE),
- on a CPU.

## Cause

`MatSeqAIJCUSPARSECopyToGPU()` stores only the non-empty rows of a matrix that uses
compressed row storage (`a->compressedrow.use`): the device `row_offsets` array has
`compressedrow.nrows + 1` entries.

The `SUBSET_NONZERO_PATTERN` branch of `MatAXPY_SeqAIJCUSPARSE()` passes these arrays to
cuSPARSE together with the full number of rows:

```c
cusparse_csr_spgeam(cy->handle, Y->rmap->n, Y->cmap->n, &a, cx->mat->descr, x->nz, ax,
                    csrx->row_offsets->data().get(), csrx->column_indices->data().get(), ...
```

`compressedrow.use` is checked only before turning the operation into an AXPY of values
(`SAME_NONZERO_PATTERN`). So if `X` (or `Y`) uses compressed row storage, cuSPARSE reads
`Y->rmap->n + 1` row offsets from an array that is shorter than that. The same code is
in `release` and in `main` (checked 2026-12-12).

`MatSeqAIJCUSPARSEMergeMats()` and `MatProductNumeric_SeqAIJCUSPARSE_SeqDENSECUDA()` in
the same file handle this case by using full row offsets.

## Reproducer

`petsc-axpy-compressed-row.c` (attached): `Y = a X + Y` with `SUBSET_NONZERO_PATTERN`,
where 7 out of 8 rows of `X` are empty, compared to the same computation using MATAIJ.

```
mpicc -o petsc-axpy-compressed-row petsc-axpy-compressed-row.c $(pkg-config --cflags --libs PETSc) -lm
./petsc-axpy-compressed-row -mat_type aijcusparse                     # X uses compressed rows
./petsc-axpy-compressed-row -mat_type aijcusparse -aypx               # MatAYPX(), as in PCGAMG
./petsc-axpy-compressed-row -mat_type aijcusparse -y_empty_rows       # X and Y use compressed rows
./petsc-axpy-compressed-row -mat_type aijcusparse -keep 2             # half of the rows are empty: no compressed rows
./petsc-axpy-compressed-row -mat_type aijcusparse -different_pattern  # DIFFERENT_NONZERO_PATTERN
```

Output on a CPU (MATAIJ; all differences are zero):

```
X: type seqaij, 32000 x 32000, 28000 empty rows (87.5%)
Y: type seqaij, 32000 x 32000, 0 empty rows (0.0%)
MatAXPY(Y, a, X): Y = a X + Y with SUBSET_NONZERO_PATTERN
Frobenius norm of the result: 628.071 (reference: 628.071)
result - reference:       relative difference 0.000e+00
(result - reference) v:   relative difference 0.000e+00
```

On the GPU the first three commands fail in the same way (the third one in `MatAXPY()`
called from `main()`, the second one with `MatAYPX()` in the stack):

```
X: type seqaijcusparse, 32000 x 32000, 28000 empty rows (87.5%)
Y: type seqaijcusparse, 32000 x 32000, 0 empty rows (0.0%)
MatAXPY(Y, a, X): Y = a X + Y with SUBSET_NONZERO_PATTERN
[0]PETSC ERROR: cuda error 700 (cudaErrorIllegalAddress) : an illegal memory access was encountered
[0]PETSC ERROR: #1 MatAXPY_SeqAIJCUSPARSE() at .../src/mat/impls/aij/seq/seqcusparse/aijcusparse.cu:2724
[0]PETSC ERROR: #2 MatAXPY() at .../src/mat/utils/axpy.c:160
[0]PETSC ERROR: #3 main() at petsc-axpy-compressed-row.c:115
```

The last two are right. `-keep 2` (half of the rows of `X` are empty, so no compressed
row storage):

```
X: type seqaijcusparse, 32000 x 32000, 16000 empty rows (50.0%)
Y: type seqaijcusparse, 32000 x 32000, 0 empty rows (0.0%)
MatAXPY(Y, a, X): Y = a X + Y with SUBSET_NONZERO_PATTERN
Frobenius norm of the result: 581.4 (reference: 581.4)
result - reference:       relative difference 0.000e+00
(result - reference) v:   relative difference 6.627e-17
```

`-different_pattern` (87.5% of the rows of `X` are empty, `DIFFERENT_NONZERO_PATTERN`):

```
Frobenius norm of the result: 628.071 (reference: 628.071)
result - reference:       relative difference 0.000e+00
(result - reference) v:   relative difference 7.121e-17
```

## Possible fix

In `MatAXPY_SeqAIJCUSPARSE()`: if `x->compressedrow.use` or `y->compressedrow.use`, either
use full row offsets (as `MatSeqAIJCUSPARSEMergeMats()` does) or fall back to
`MatAXPY_SeqAIJ()`.

## Workaround

`-pc_gamg_agg_nsmooths 0`, or a different preconditioner.

## Notes for us before submitting

- The GPU run used the conda-forge build of PETSc 3.26.2 for Open MPI (the application
  failed with the build for MPICH, too). We have not built `main`; its source has the
  same code.
- Existing reports: none found (GitLab API search on 2026-12-12 for
  `MatAXPY_SeqAIJCUSPARSE`, `compressedrow cusparse`, `SUBSET_NONZERO_PATTERN cusparse`,
  `PCGAMGOptimizeProlongator cuda`, `csrgeam`, `cudaErrorIllegalAddress gamg`, `spgeam`).
  Issue #1935 ("MPIAIJKOKKOS: out-of-bounds device write in cuSPARSE SpGEMM during GAMG
  setup") has the same caller but fails in a Kokkos matrix product: probably unrelated,
  possibly worth a cross-reference. Numbers come from an automated search: open them
  before citing.
- Attach `petsc-axpy-compressed-row.c`.
- In the application the option is `-bp_mg_coarse_pc_gamg_agg_nsmooths 0` (GAMG is the
  coarse solver of PCMG); with it the solve needs the same number of iterations as on a
  CPU with smoothing (SNES 8, KSP 14).

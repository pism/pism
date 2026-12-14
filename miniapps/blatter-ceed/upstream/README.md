# Drafts of upstream bug reports (nothing here was submitted)

Seven problems found while running the mini-app on GPUs (`PORTING_NOTES.md`, sections
4.1, 6.4, 6.8 and 7.8). libCEED uses GitHub issues; PETSc uses GitLab issues
(https://gitlab.com/petsc/petsc/-/issues), not GitHub.

| Draft | For | Already reported? | Ready? |
|---|---|---|---|
| `libceed-1-unchecked-kernel-launches.md` | libCEED | no | yes (rests on the source; no reproducer possible without a mismatched toolkit) |
| `libceed-2-assembly-after-apply.md` | libCEED | the CPU version was (#1947, fixed by #1948); the GPU question asked there was never answered | yes: the reproducer shows it on the GPU |
| `petsc-1-galerkin-block-size.md` | PETSc | no; related merge requests !8098, !8143 | yes: the reproducer confirms the problem and its cause on the GPU |
| `petsc-2-ptap-after-coo.md` | PETSc | possibly: issue #2018 looks related (read it first, then decide between a new issue and a comment there) | yes: the reproducer shows it on the GPU |
| `petsc-3-axpy-compressed-row.md` | PETSc | no (searched 2026-12-12) | yes: the reproducer shows it on the GPU |
| `petsc-4-pbjacobi-mpiaijcusparse.md` | PETSc | not searched yet | yes, after that search: the reproducer shows it on the GPU, the cause is in the source |
| `petsc-5-ptap-two-gpus.md` | PETSc | not searched yet | yes, after that search: the reproducer shows it on two GPUs; the cause is unknown |

The search for existing reports (2026-12-11; 2026-12-12 for `petsc-3`) used the GitHub and GitLab search APIs with
the queries listed in each draft. Issue and merge request numbers come from that
automated search: open them before citing.

## Reproducers

`libceed-assemble-after-apply.c` was run on the GPU (2026-12-11): `/gpu/cuda/ref` is
wrong (off by 1.05556), `/cpu/self` and `/gpu/cuda/gen` are right.

`petsc-coo-galerkin.c` was run on the GPU (2026-12-11):

- the interpolation matrix and the Galerkin product have block size 1 (`petsc-1`);
- the first `MatPtAP()` (`MAT_INITIAL_MATRIX`) after `MatSetValuesCOO()` returns zeros,
  with values in host or in device memory; the second one (`MAT_REUSE_MATRIX`) is
  right; `-sync_host` and `-use_setvalues` give the right result (`petsc-2`).

On the GPU machine, in the environment used to build the mini-app:

```bash
cd ~/blatter-ceed/upstream
export PKG_CONFIG_PATH=$HOME/local/blatter-gpu/ceed/lib/pkgconfig:$CONDA_PREFIX/lib/pkgconfig:$PKG_CONFIG_PATH
export PETSC_OPTIONS="-use_gpu_aware_mpi 0"
```

libCEED (`libceed-2`):

```bash
cc -o libceed-assemble-after-apply libceed-assemble-after-apply.c $(pkg-config --cflags --libs ceed) -lm \
    -Wl,-rpath,$HOME/local/blatter-gpu/ceed/lib -Wl,--allow-shlib-undefined
for r in /cpu/self /gpu/cuda/ref /gpu/cuda/gen; do ./libceed-assemble-after-apply $r; done
```

PETSc (`petsc-1` and `petsc-2`):

```bash
mpicc -o petsc-coo-galerkin petsc-coo-galerkin.c $(pkg-config --cflags --libs PETSc) -lm
gpu="-dm_mat_type aijcusparse -dm_vec_type cuda"
for extra in "" "-host_values" "-sync_host" "-use_setvalues"; do echo "#### $extra"; ./petsc-coo-galerkin $gpu $extra; done
```

`petsc-axpy-compressed-row.c` was run on the GPU (2026-12-12): `MatAXPY()` and
`MatAYPX()` with `SUBSET_NONZERO_PATTERN` fail with `cudaErrorIllegalAddress` if `X` uses
compressed row storage (87.5% of its rows are empty); with half of the rows empty and
with `DIFFERENT_NONZERO_PATTERN` the results are right (`petsc-3`). The first three
commands fail, the last two do not:

```bash
mpicc -o petsc-axpy-compressed-row petsc-axpy-compressed-row.c $(pkg-config --cflags --libs PETSc) -lm
for extra in "" "-aypx" "-y_empty_rows" "-keep 2" "-different_pattern"; do echo "#### $extra"; ./petsc-axpy-compressed-row -mat_type aijcusparse -log_view_gpu_time $extra 2>&1 | grep -E "^[XYMFr(]|cuda error|#[1-6] "; done
```

`petsc-pbjacobi-block-size.c` was run on the GPU (2026-12-14; `petsc-4`). On CPUs and on
1 GPU rank: block size 4 for the matrix and its diagonal block, 71 iterations with
PCPBJACOBI. On 2 GPU ranks the diagonal block has block size 1 right after
`DMCreateMatrix()`; PCJACOBI takes 140 iterations, PCPBJACOBI crashes (SEGV), and with
`-fix_block_size` it takes 71:

```bash
mpicc -o petsc-pbjacobi-block-size petsc-pbjacobi-block-size.c $(pkg-config --cflags --libs PETSc) -lm
gpu="-dm_mat_type aijcusparse -dm_vec_type cuda"
for run in "2:" "1:$gpu" "2:$gpu -no_solve" "2:$gpu -pc_type jacobi" "2:$gpu -fix_block_size" "2:$gpu"; do echo "#### ${run%%:*} rank(s), ${run#*:}"; mpiexec -n ${run%%:*} ./petsc-pbjacobi-block-size ${run#*:} 2>&1 | grep -E "^[A-Za-z-]+:|PETSC ERROR: [A-Za-z#]|SEGV|signal"; done 2>&1 | tee petsc-pbjacobi-block-size.log
```

`petsc-ptap-two-gpus.c` was run on two GPUs, one rank each (2026-12-14; `petsc-5`): it
fails like the application. 200 x 200 works on 2 ranks, 300 x 300 works on 1 rank and
fails on 2 with `CUSPARSE_STATUS_INSUFFICIENT_RESOURCES` at the same two source lines:

```bash
mpicc -o petsc-ptap-two-gpus petsc-ptap-two-gpus.c $(pkg-config --cflags --libs PETSc) -lm
gpu="-dm_mat_type aijcusparse -dm_vec_type cuda -use_gpu_aware_mpi 0"
for run in "2:-m 200" "2:-m 200 $gpu" "1:-m 300 $gpu" "2:-m 300 $gpu"; do echo "#### ${run%%:*} rank(s), ${run#*:}"; mpiexec -n ${run%%:*} ./petsc-ptap-two-gpus ${run#*:} 2>&1 | grep -E "^[A-Za-z]|PETSC ERROR: [A-Za-z#]"; done 2>&1 | tee petsc-ptap-two-gpus.log
```

`petsc-gamg-rebuild.c` is not attached to a draft. It was written to find out why
rebuilding GAMG after correcting the block size of a Galerkin coarse operator hangs in
cuSPARSE in the MOLHO mini-app (`PORTING_NOTES.md`, section 7.8). On the GPU (L40S,
2026-12-14) it does **not** hang, with its own matrix: all combinations of
`-set_block_size` and `-rebuild` give the CPU's results. What it does show:

- `-use_ptap`: a `MatPtAP()` of a matrix that is a product itself gives a matrix of
  zeros (added to `petsc-2`);
- `-set_block_size after -rebuild reset`: after `PCReset()` GAMG cannot have more levels
  than it had before (2 instead of 3 here; also on CPUs with `-discard_block_size`).
  Harmless here; not drafted.

`-load <file>` reads the finest grid matrix from a file, to try the mini-app's Jacobian
(`molho ... -molho_snes_max_it 1 -molho_ksp_view_pmat binary:<file>`). Not run on a GPU
yet.

The hang itself is, very likely, PETSc issue #2018 ("CUDA: deadlock in
`cusparseSpGEMM_compute` from `MatProductSymbolic_ABC_Basic`", opened 2026-12-01, open
when read on 2026-12-14; its comments were not read): the same stack, and according to
its description the second symbolic product of a `MatPtAP()` copies the host values of
the intermediate product `A P` to the GPU, which were allocated and never set, and
cuSPARSE spins if they contain a NaN with all bits set. Confirmed for the mini-app
(L40S, 2026-12-14): the `molho` of commit `490749bc6` hangs in the ISMIP-HOM A test on
80 x 80 nodes (twice) and converges with `MALLOC_PERTURB_=255` and with
`MALLOC_PERTURB_=85` (glibc: new and freed memory are filled), see `PORTING_NOTES.md`,
section 7.8. `petsc-gamg-rebuild.c -poison_heap 30` (fill heap memory with 0xFF bytes
and free it before anything else) does **not** hang, so this program is not a
reproducer for #2018.

A comment on #2018 could say: seen with PETSc 3.26.2 from conda-forge in
`PCGAMGCreateLevel_GAMG()` -> `MatPtAP()` when GAMG is set up a second time after
`PCReset()`; `MALLOC_PERTURB_=255` avoids it. Not drafted.

```bash
mpicc -o petsc-gamg-rebuild petsc-gamg-rebuild.c $(pkg-config --cflags --libs PETSc) -lm
```

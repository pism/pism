# Drafts of upstream bug reports (nothing here was submitted)

Five problems found while running the mini-app on a GPU (`PORTING_NOTES.md`, sections
4.1 and 6.4). libCEED uses GitHub issues; PETSc uses GitLab issues
(https://gitlab.com/petsc/petsc/-/issues), not GitHub.

| Draft | For | Already reported? | Ready? |
|---|---|---|---|
| `libceed-1-unchecked-kernel-launches.md` | libCEED | no | yes (rests on the source; no reproducer possible without a mismatched toolkit) |
| `libceed-2-assembly-after-apply.md` | libCEED | the CPU version was (#1947, fixed by #1948); the GPU question asked there was never answered | yes: the reproducer shows it on the GPU |
| `petsc-1-galerkin-block-size.md` | PETSc | no; related merge requests !8098, !8143 | yes: the reproducer confirms the problem and its cause on the GPU |
| `petsc-2-ptap-after-coo.md` | PETSc | possibly: issue #2018 looks related (read it first, then decide between a new issue and a comment there) | yes: the reproducer shows it on the GPU |
| `petsc-3-axpy-compressed-row.md` | PETSc | no (searched 2026-12-12) | yes: the reproducer shows it on the GPU |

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

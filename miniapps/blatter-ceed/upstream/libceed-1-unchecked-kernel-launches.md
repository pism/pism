# DRAFT for https://github.com/CEED/libCEED/issues — not submitted

**Title:** cuda-ref: failed launches of precompiled vector kernels are not detected (silently wrong results)

## Summary

The wrappers in `backends/cuda-ref/kernels/cuda-ref-vector.cu` (`CeedDeviceSetValue_Cuda()`,
`CeedDeviceAXPY_Cuda()`, ...) launch a kernel and `return 0` without checking for CUDA
errors. If the kernels cannot be loaded, `CeedVectorSetValue()` and friends do nothing and
report success. In our case `CeedOperatorLinearAssemble()` with `/gpu/cuda/ref` returned a
matrix of zeros, with no error from libCEED.

## How we got there

- GPU: RTX 3090 (compute capability 8.6), driver 580.196, which supports CUDA 13.0.
- libCEED v1.1.2 built from source with `nvcc` from CUDA 13.2 (newer than the driver),
  without `CUDA_TARGETS`.
- With these settings the precompiled kernels in `cuda-ref-vector.cu` have to be
  recompiled by the driver when they are first used. The driver rejects them with
  `cudaErrorUnsupportedPtxVersion` (222), because the toolkit is newer than the driver.

What we saw:

- `/gpu/cuda/gen`: everything worked (operator application and assembly agree with a CPU
  implementation to round-off).
- `/gpu/cuda/ref`: residuals were right, but the Jacobian assembled by
  `CeedOperatorLinearAssemble()` was zero in all rows of free nodes (relative difference
  1.0 to a CPU implementation). libCEED reported no error.
- The error surfaced in the next library that checks the CUDA error state, PETSc:
  `MatSetValuesCOO()` failed with `cudaErrorUnsupportedPtxVersion`, which looked like a
  PETSc problem.

Rebuilding libCEED with `CUDA_TARGETS=sm_86` (no run-time recompilation) fixed it.

## In the code

`backends/cuda-ref/kernels/cuda-ref-vector.cu`, identical in v1.1.2 and in `main` (checked
2026-12-11): all nine wrappers (`CeedDeviceCopyStrided_Cuda`, `CeedDeviceSetValue_Cuda`,
`CeedDeviceSetValueStrided_Cuda`, `CeedDeviceReciprocal_Cuda`, `CeedDeviceScale_Cuda`,
`CeedDeviceFilter_Cuda`, `CeedDeviceAXPY_Cuda`, `CeedDeviceAXPBY_Cuda`,
`CeedDevicePointwiseMult_Cuda`) have the form

```c
extern "C" int CeedDeviceSetValue_Cuda(CeedScalar *d_array, CeedSize length, CeedScalar val) {
  ...
  setValueK<<<grid_size, block_size>>>(d_array, length, val);
  return 0;
}
```

The callers in `ceed-cuda-ref-vector.c` wrap these in `CeedCallBackend()`, so an error
code would be propagated, but the wrappers never return one.

## Suggestion

Check `cudaGetLastError()` after each launch and return an error. It does not synchronize,
so it should not cost anything measurable. The assembly path needs
`CeedVectorSetValue(active_inputs[in], 1.0)` to work, so a failure there should not be
silent.

## Related

- #1587 / #1588 (NVRTC compiles to CUBIN when supported) dealt with the same driver/toolkit
  mismatch for JIT-compiled kernels. The kernels in `cuda-ref-vector.cu` are compiled by
  `nvcc` at build time and are not covered by that.
- #2001 (multi-arch CUDA binaries, `CUDA_TARGETS`) is what we used as the workaround.

I did not find an existing report about the missing error checks (searched issues and
pull requests for `cudaGetLastError`, `cuda-ref-vector`, `CeedDeviceSetValue_Cuda`,
`UnsupportedPtxVersion`, `PTX cuda`, `CUDA_TARGETS`).

## Notes for us before submitting

- No standalone reproducer: reproducing needs a CUDA toolkit newer than the driver and a
  build without `CUDA_TARGETS`. The report rests on the code and on what we observed.
- Context, if wanted: https://github.com/pism/pism/tree/ceed/miniapps/blatter-ceed
  (`PORTING_NOTES.md`, section 4.1, items 13 and 14).

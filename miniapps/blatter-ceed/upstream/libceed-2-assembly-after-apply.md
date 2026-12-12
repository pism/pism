# DRAFT for https://github.com/CEED/libCEED — not submitted

This is the GPU counterpart of #1947 ("CeedOperatorLinearAssembleQFunctionCore_Ref Missing
zeroing out active input vectors"), which was fixed for CPU backends in #1948. In #1947 a
maintainer asked whether GPU backends are affected, and nobody answered. This could be a
comment there or a new issue referring to it; a new issue is probably better since #1947
is closed.

**Title:** cuda-ref (and hip-ref?): QFunction assembly after CeedOperatorApply() uses dirty active input buffers (GPU counterpart of #1947)

## Summary

With `/gpu/cuda/ref`, `CeedOperatorLinearAssembleQFunction()` (and so
`CeedOperatorLinearAssemble()`) gives a wrong result if the operator was applied since
the previous assembly and an active input has more than two components. The storage of
active inputs at quadrature points is zeroed during the first assembly only, and
`CeedOperatorApplyAdd_Cuda()` writes to the same storage.

This is the usual situation in a Newton-Krylov solver that applies the Jacobian
matrix-free and assembles it for a preconditioner.

## Reproducer

`libceed-assemble-after-apply.c` (attached): a 1D mass operator for a field with 3
components (gallery QFunctions `Mass1DBuild` and `Vector3MassApply`). It assembles the
QFunction, applies the operator to a non-zero vector, assembles again and compares.

```
cc -o libceed-assemble-after-apply libceed-assemble-after-apply.c $(pkg-config --cflags --libs ceed) -lm
./libceed-assemble-after-apply /cpu/self
./libceed-assemble-after-apply /gpu/cuda/ref
./libceed-assemble-after-apply /gpu/cuda/gen
```

Output with libCEED v1.1.2 (RTX 3090, driver 580.196, libCEED built with
`CUDA_TARGETS=sm_86`):

```
/cpu/self: assembled QFunction: 108 values, max |value| = 0.111111
/cpu/self: max |after apply - before apply| = 0: ok
/gpu/cuda/ref: assembled QFunction: 108 values, max |value| = 0.111111
/gpu/cuda/ref: max |after apply - before apply| = 1.05556: DIFFERENT
/gpu/cuda/gen: assembled QFunction: 108 values, max |value| = 0.111111
/gpu/cuda/gen: max |after apply - before apply| = 0: ok
```

The second assembly with `/gpu/cuda/ref` is wrong by about 10 times the largest correct
value.

## In the code

`backends/cuda-ref/ceed-cuda-ref-operator.c`, `CeedOperatorLinearAssembleQFunctionCore_Cuda()`;
the lines below are the same in v1.1.2 and in `main` (checked 2026-12-11).

Active inputs are zeroed only when the list of active inputs is built, i.e. in the first
call:

```c
  // Count number of active input fields
  if (!num_active_in) {
    for (CeedInt i = 0; i < num_input_fields; i++) {
      ...
      if (l_vec == CEED_VECTOR_ACTIVE) {
        CeedCallBackend(CeedQFunctionFieldGetSize(qf_input_fields[i], &size));
        CeedCallBackend(CeedVectorSetValue(impl->q_vecs_in[i], 0.0));
        CeedCallBackend(CeedVectorGetArray(impl->q_vecs_in[i], CEED_MEM_DEVICE, &q_vec_array));
        ...
          CeedCallBackend(CeedVectorSetArray(active_inputs[num_active_in + field], CEED_MEM_DEVICE, CEED_USE_POINTER,
                                             &q_vec_array[field * Q * num_elem]));
```

The assembly loop sets one component to 1 and resets the previous one, assuming that all
the others are zero:

```c
  for (CeedInt in = 0; in < num_active_in; in++) {
    // Set Inputs
    CeedCallBackend(CeedVectorSetValue(active_inputs[in], 1.0));
    if (num_active_in > 1) {
      CeedCallBackend(CeedVectorSetValue(active_inputs[(in + num_active_in - 1) % num_active_in], 0.0));
    }
```

`CeedOperatorApplyAdd_Cuda()` calls `CeedOperatorInputBasis_Cuda()` with
`skip_active = false`, which writes the active input at quadrature points to the same
`impl->q_vecs_in[i]`:

```c
  CeedVector   l_vec, e_vec = impl->e_vecs_in[input_field], q_vec = impl->q_vecs_in[input_field];
  ...
      CeedCallBackend(CeedBasisApply(basis, num_elem, CEED_NOTRANSPOSE, eval_mode, e_vec, q_vec));
```

So in an assembly that follows an application, step `in` of the loop sees 1 in component
`in`, 0 in component `in - 1` and leftovers of the last application in all components
that were not reset yet. With one or two components nothing is left over, which is why
this needs at least three.

`CeedOperatorLinearAssembleQFunctionCore_Hip()` in `backends/hip-ref/ceed-hip-ref-operator.c`
has the same lines in `main`. I could not test HIP.

`/gpu/cuda/gen` is not affected (see the output above).

## How we noticed

A Jacobian of a Blatter-Pattyn ice flow model (2 velocity components in 3D, so the
gradient input has 6 components) assembled with `/gpu/cuda/ref` after a matrix-free
application differed from a CPU implementation by a relative 5e-7. The size of the error
matched the size of the vector the operator was applied to (3e-6). Assemblies that did
not follow an application agreed to round-off.

## Workaround

Apply the operator to a zero vector before assembling.

## Suggestion

Do what #1948 did for CPU backends: clear active input buffers at the beginning of each
QFunction assembly, not only when the list of active inputs is built.

## Notes for us before submitting

- The reproducer was run on the GPU on 2026-12-11; the output above is from that run.
- Attach `libceed-assemble-after-apply.c`.
- Details of #1947 and #1948 above come from an automated read of the GitHub pages; check
  them before citing.

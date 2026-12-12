// Reproducer: CeedOperatorLinearAssembleQFunction() after CeedOperatorApply() on the same
// operator.
//
// A 1D mass operator for a field with 3 components (gallery QFunctions "Mass1DBuild" and
// "Vector3MassApply"). Its assembled QFunction is a 3 x 3 matrix at each quadrature point:
// qdata on the diagonal and zeros elsewhere. It is assembled twice: before and after
// applying the operator to a non-zero vector. The two results have to be identical.
//
//   cc -o libceed-assemble-after-apply libceed-assemble-after-apply.c $(pkg-config --cflags --libs ceed) -lm
//   ./libceed-assemble-after-apply /cpu/self
//   ./libceed-assemble-after-apply /gpu/cuda/ref
#include <ceed.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define NUM_ELEM 4
#define P 2
#define Q 3
#define NUM_COMP 3
#define NUM_NODES (NUM_ELEM + 1)

// Assemble the QFunction of `op` and copy the result to `values` (allocated here).
static int Assemble(CeedOperator op, CeedSize *size, CeedScalar **values) {
  CeedVector          assembled;
  CeedElemRestriction rstr;
  const CeedScalar   *array;

  CeedOperatorLinearAssembleQFunction(op, &assembled, &rstr, CEED_REQUEST_IMMEDIATE);
  CeedVectorGetLength(assembled, size);
  *values = malloc(*size * sizeof(CeedScalar));
  CeedVectorGetArrayRead(assembled, CEED_MEM_HOST, &array);
  for (CeedSize i = 0; i < *size; i++) (*values)[i] = array[i];
  CeedVectorRestoreArrayRead(assembled, &array);
  CeedVectorDestroy(&assembled);
  CeedElemRestrictionDestroy(&rstr);
  return 0;
}

int main(int argc, char **argv) {
  const char         *resource = argc > 1 ? argv[1] : "/cpu/self";
  Ceed                ceed;
  CeedElemRestriction rstr_x, rstr_u, rstr_q;
  CeedBasis           basis_x, basis_u;
  CeedQFunction       qf_setup, qf_mass;
  CeedOperator        op_setup, op_mass;
  CeedVector          x, qdata, u, v;
  CeedInt             ind[NUM_ELEM * P], strides[3] = {1, Q, Q};
  CeedScalar          x_array[NUM_NODES], u_array[NUM_COMP * NUM_NODES];
  CeedScalar         *before, *after, max_difference = 0.0, max_value = 0.0;
  CeedSize            size;

  CeedInit(resource, &ceed);

  for (CeedInt i = 0; i < NUM_NODES; i++) x_array[i] = (CeedScalar)i / NUM_ELEM;
  for (CeedInt e = 0; e < NUM_ELEM; e++) {
    ind[P * e + 0] = e;
    ind[P * e + 1] = e + 1;
  }
  CeedVectorCreate(ceed, NUM_NODES, &x);
  CeedVectorSetArray(x, CEED_MEM_HOST, CEED_COPY_VALUES, x_array);

  CeedElemRestrictionCreate(ceed, NUM_ELEM, P, 1, 1, NUM_NODES, CEED_MEM_HOST, CEED_COPY_VALUES, ind, &rstr_x);
  CeedElemRestrictionCreate(ceed, NUM_ELEM, P, NUM_COMP, NUM_NODES, NUM_COMP * NUM_NODES, CEED_MEM_HOST, CEED_COPY_VALUES, ind, &rstr_u);
  CeedElemRestrictionCreateStrided(ceed, NUM_ELEM, Q, 1, Q * NUM_ELEM, strides, &rstr_q);
  CeedBasisCreateTensorH1Lagrange(ceed, 1, 1, P, Q, CEED_GAUSS, &basis_x);
  CeedBasisCreateTensorH1Lagrange(ceed, 1, NUM_COMP, P, Q, CEED_GAUSS, &basis_u);

  // quadrature data
  CeedVectorCreate(ceed, Q * NUM_ELEM, &qdata);
  CeedQFunctionCreateInteriorByName(ceed, "Mass1DBuild", &qf_setup);
  CeedOperatorCreate(ceed, qf_setup, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op_setup);
  CeedOperatorSetField(op_setup, "dx", rstr_x, basis_x, CEED_VECTOR_ACTIVE);
  CeedOperatorSetField(op_setup, "weights", CEED_ELEMRESTRICTION_NONE, basis_x, CEED_VECTOR_NONE);
  CeedOperatorSetField(op_setup, "qdata", rstr_q, CEED_BASIS_NONE, CEED_VECTOR_ACTIVE);
  CeedOperatorApply(op_setup, x, qdata, CEED_REQUEST_IMMEDIATE);

  // the mass operator for a field with 3 components
  CeedQFunctionCreateInteriorByName(ceed, "Vector3MassApply", &qf_mass);
  CeedOperatorCreate(ceed, qf_mass, CEED_QFUNCTION_NONE, CEED_QFUNCTION_NONE, &op_mass);
  CeedOperatorSetField(op_mass, "u", rstr_u, basis_u, CEED_VECTOR_ACTIVE);
  CeedOperatorSetField(op_mass, "qdata", rstr_q, CEED_BASIS_NONE, qdata);
  CeedOperatorSetField(op_mass, "v", rstr_u, basis_u, CEED_VECTOR_ACTIVE);

  // 1. assemble
  Assemble(op_mass, &size, &before);

  // 2. apply to a non-zero vector
  for (CeedInt i = 0; i < NUM_COMP * NUM_NODES; i++) u_array[i] = 1.0 + i;
  CeedVectorCreate(ceed, NUM_COMP * NUM_NODES, &u);
  CeedVectorSetArray(u, CEED_MEM_HOST, CEED_COPY_VALUES, u_array);
  CeedVectorCreate(ceed, NUM_COMP * NUM_NODES, &v);
  CeedOperatorApply(op_mass, u, v, CEED_REQUEST_IMMEDIATE);

  // 3. assemble again
  Assemble(op_mass, &size, &after);

  for (CeedSize i = 0; i < size; i++) {
    max_difference = fmax(max_difference, fabs(after[i] - before[i]));
    max_value      = fmax(max_value, fabs(before[i]));
  }
  printf("%s: assembled QFunction: %d values, max |value| = %g\n", resource, (int)size, max_value);
  printf("%s: max |after apply - before apply| = %g: %s\n", resource, max_difference, max_difference > 1e-12 ? "DIFFERENT" : "ok");

  free(before);
  free(after);
  CeedVectorDestroy(&x);
  CeedVectorDestroy(&qdata);
  CeedVectorDestroy(&u);
  CeedVectorDestroy(&v);
  CeedOperatorDestroy(&op_setup);
  CeedOperatorDestroy(&op_mass);
  CeedQFunctionDestroy(&qf_setup);
  CeedQFunctionDestroy(&qf_mass);
  CeedBasisDestroy(&basis_x);
  CeedBasisDestroy(&basis_u);
  CeedElemRestrictionDestroy(&rstr_x);
  CeedElemRestrictionDestroy(&rstr_u);
  CeedElemRestrictionDestroy(&rstr_q);
  CeedDestroy(&ceed);
  return max_difference > 1e-12 ? 1 : 0;
}

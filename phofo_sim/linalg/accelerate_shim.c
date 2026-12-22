// Apple Accelerate's sparse direct solver for complex double matrices, as plain C functions that ctypes can call.
//
// Accelerate's own interface (Sparse/Solve.h) is inline functions that take structures by value, which ctypes
// cannot call. solvers/accelerate.py compiles this file once, with
//     clang -O2 -shared -o <cache>/accelerate_shim_<hash>.dylib accelerate_shim.c -framework Accelerate
// and loads the result. Complex matrices need macOS 15.5 or later.
#include <Accelerate/Accelerate.h>
#include <dispatch/dispatch.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  SparseMatrixStructureComplex structure;
  SparseOpaqueSymbolicFactorization symbolic;
  SparseOpaqueFactorization_Complex_Double numeric;
  int has_symbolic;
  int has_numeric;
} phofo_factorization;

// Run `work` with Accelerate's threads divided by `nesting` (1: all of them).
//
// Accelerate takes its number of threads from the environment variable VECLIB_MAXIMUM_THREADS, once per process
// and at numpy's import already; it has no call to change it. But its sparse solver shares out its work with
// dispatch_apply, and Grand Central Dispatch gives a dispatch_apply that runs inside another one the cores divided
// by the iterations of the outer one. So the work runs as the first of `nesting` iterations; the others do nothing.
static void run_nested(int nesting, void (^work)(void)) {
  if (nesting <= 1) {
    work();
    return;
  }
  dispatch_apply((size_t)nesting, DISPATCH_APPLY_AUTO, ^(size_t iteration) {
    if (iteration == 0) work();
  });
}

// Accelerate reports a wrong parameter through this callback; without one it stops the process. Not per thread:
// with `nesting` the work runs on another thread than the caller's.
static char parameter_error[512];
static void keep_parameter_error(const char *message) {
  strncpy(parameter_error, message, sizeof(parameter_error) - 1);
}
const char *phofo_accelerate_parameter_error(void) { return parameter_error; }

// The symbolic factorization (ordering and structure of the factor) of an n x n matrix in compressed sparse
// column format: all of it for kind SparseOrdinary (0), its lower triangle for SparseSymmetric (3, A = A^T) and
// SparseHermitian (7). `factorization` and `ordering` are Accelerate's SparseFactorization_t and SparseOrder_t.
// Returns the handle for the calls below; *status is Accelerate's SparseStatus_t (0: fine). *factor_bytes and
// *workspace_bytes are what the numerical factorization will need at least (more if pivots are delayed).
// The two index arrays must stay alive until phofo_accelerate_numeric has returned. `nesting`: see run_nested.
phofo_factorization *phofo_accelerate_symbolic(int n, long *column_starts, int *row_indices, int kind,
                                               int factorization, int ordering, int nesting, double *factor_bytes,
                                               double *workspace_bytes, int *status) {
  parameter_error[0] = 0;
  phofo_factorization *f = calloc(1, sizeof(phofo_factorization));
  if (!f) {
    *status = SparseInternalError;
    return NULL;
  }
  SparseAttributesComplex_t attributes = {0};
  attributes.kind = kind;
  attributes.triangle = SparseLowerTriangle;
  f->structure = (SparseMatrixStructureComplex){.rowCount = n,
                                                .columnCount = n,
                                                .columnStarts = column_starts,
                                                .rowIndices = row_indices,
                                                .attributes = attributes,
                                                .blockSize = 1};
  SparseSymbolicFactorOptions options = _SparseDefaultSymbolicFactorOptions;
  options.orderMethod = (SparseOrder_t)ordering;
  options.reportError = keep_parameter_error;
  run_nested(nesting, ^{
    f->symbolic = SparseFactor((SparseFactorization_t)factorization, f->structure, options);
  });
  f->has_symbolic = 1;
  *status = f->symbolic.status;
  // Accelerate gives the sizes for real numbers; complex ones take twice as much (Solve.h).
  *factor_bytes = 2.0 * (double)f->symbolic.factorSize_Double;
  *workspace_bytes = 2.0 * (double)f->symbolic.workspaceSize_Double;
  return f;
}

// The numerical factorization, with Accelerate's default pivoting and scaling. `values` belong to the row
// indices given to phofo_accelerate_symbolic. Returns Accelerate's SparseStatus_t (0: fine).
int phofo_accelerate_numeric(phofo_factorization *f, double _Complex *values, int nesting) {
  parameter_error[0] = 0;
  SparseMatrix_Complex_Double matrix = {.structure = f->structure, .data = values};
  run_nested(nesting, ^{
    f->numeric = SparseFactor(f->symbolic, matrix, _SparseDefaultNumericFactorOptions_Complex_Double);
  });
  f->has_numeric = 1;
  return f->numeric.status;
}

// Solve A X = B in place: `values` holds the n x count right-hand sides column by column, then the solutions.
void phofo_accelerate_solve(phofo_factorization *f, double _Complex *values, int n, int count, int nesting) {
  DenseMatrix_Complex_Double right_hand_sides = {.rowCount = n, .columnCount = count, .columnStride = n};
  right_hand_sides.data = values;
  memset(&right_hand_sides.attributes, 0, sizeof(right_hand_sides.attributes));
  run_nested(nesting, ^{
    SparseSolve(f->numeric, right_hand_sides);
  });
}

void phofo_accelerate_free(phofo_factorization *f) {
  if (!f) return;
  if (f->has_numeric) SparseCleanup(f->numeric);
  if (f->has_symbolic) SparseCleanup(f->symbolic);
  free(f);
}

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP _grtools_matrixloglikC(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _grtools_matrixloglikC_r3x3(SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"_grtools_matrixloglikC", (DL_FUNC) &_grtools_matrixloglikC, 5},
  {"_grtools_matrixloglikC_r3x3", (DL_FUNC) &_grtools_matrixloglikC_r3x3, 5},
  {NULL, NULL, 0}
};

void R_init_grtools(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
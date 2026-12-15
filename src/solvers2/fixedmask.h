/* Private fixed-variable state shared by the ASL2 evaluators. */
#ifndef ASL_FIXEDMASK_H
#define ASL_FIXEDMASK_H
#include "asl.h"

/* Each dependency is a pair of offsets in ew->w. Negative offsets are
 * numeric constants, all represented by one extra byte at active[-1]. */
 typedef struct {
	int dst, src;
	} MaskOp;

 typedef struct FixedMask {
	MaskOp *ops;
	unsigned char *active, *fixed;
	size_t nops, capacity, nslots;
	int enabled, zero;
	} FixedMask;

#define fixed_zero(ew) ((ew)->fixedmask && (ew)->fixedmask->zero)

#ifdef __cplusplus
extern "C" {
#endif
 extern void mask_edge_ASL(FixedMask*, int, int);
 extern void mask_compile1_ASL(EvalWorkspace*, FixedMask*);
 extern int fixed_exponent_ASL(EvalWorkspace*, int, real);
 extern int inactive_ew_ASL(EvalWorkspace*, int);
 extern void fixed_vector_ASL(EvalWorkspace*, real*);
 extern void fixed_row_ASL(EvalWorkspace*, real*, cgrad*, int);
 extern void fixed_dense_ASL(EvalWorkspace*, real*, int, fint);
 extern void fixed_sparse_ASL(EvalWorkspace*, real*, SputInfo*);
 extern void fixed_product_ASL(EvalWorkspace*, real*, varno_t, cgrad*, ograd*);
#ifdef __cplusplus
}
#endif
#endif

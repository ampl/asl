/* Contributed by Sergei Bochkanov, 2026. */
/* Private fixed-variable state shared by the ASL2 evaluators
 * (setfixedmask, specifications.md section 2.9). */
#ifndef ASL_FIXEDMASK_H
#define ASL_FIXEDMASK_H
#include "asl.h"

/* One dependency: the value in slot dst is computed from the value in
 * slot src. Both are offsets in ew->w in units of real: scalar slots
 * for fg_read, Eresult and Varval records for pfgh_read (the offset of
 * a record's first real). Numeric constants have no slot of their own;
 * every constant operand is src = -1, whose activity byte is
 * active[-1] and always says "inactive". */
 typedef struct {
	int dst, src;
	} MaskOp;

 typedef struct FixedMask {
	/* The dependency list: compiled once per workspace, on the first
	 * nonempty mask, in evaluation order; replayed on every change of
	 * the fixed set. ops[0 .. nops-1] hold the pairs; capacity is the
	 * allocated length while the list is compiled. */
	MaskOp *ops;
	size_t nops, capacity;
	/* active[0 .. nslots-1]: one byte per real slot of ew->w, 0 for
	 * "unknown" (no dependency seen: treated as active), MaskInactive
	 * or MaskActive (fixedmask.c). active[-1] belongs to constants. */
	unsigned char *active;
	size_t nslots;
	/* fixed[0 .. n_var-1]: the caller's last nonempty mask, in x order
	 * (the order of the caller's x, before asl->i.vmap). */
	unsigned char *fixed;
	/* enabled: the mask is in force; 0 after a clear, which keeps the
	 * list, the activity array and fixed[] for a later reuse. While it
	 * is 0 the evaluators behave as without a mask.
	 * zero: ASL_fixed_zero is in force (only while enabled): the entry
	 * points write positive zeros into fixed positions of their
	 * outputs. It changes no internal state. */
	int enabled, zero;
	/* list[0 .. nfixed-1]: the fixed variables in increasing x order,
	 * so that zeroing costs O(nfixed) rather than O(n_var). */
	int *list, nfixed;
	/* p[0 .. n_var-1]: scratch for the direction of a Hessian-vector
	 * product with its fixed components set to zero (allocated by the
	 * first product with a mask). */
	real *p;
	} FixedMask;

#define fixed_zero(ew) ((ew)->fixedmask && (ew)->fixedmask->zero)
#define fixed_on(ew) ((ew)->fixedmask && (ew)->fixedmask->enabled)

#ifdef __cplusplus
extern "C" {
#endif
 extern void mask_edge_ASL(FixedMask*, int, int);
 extern void mask_compile1_ASL(EvalWorkspace*, FixedMask*);
 extern int fixed_exponent_ASL(EvalWorkspace*, int, real);
 extern int inactive_ew_ASL(EvalWorkspace*, int);
 extern const real *fixed_direction_ASL(EvalWorkspace*, const real*);
 extern void fixed_vector_ASL(EvalWorkspace*, real*);
 extern void fixed_row_ASL(EvalWorkspace*, real*, cgrad*, int);
 extern void fixed_dense_ASL(EvalWorkspace*, real*, int, fint);
 extern void fixed_sparse_ASL(EvalWorkspace*, real*, SputInfo*);
 extern void fixed_product_ASL(EvalWorkspace*, real*, varno_t, cgrad*, ograd*);
#ifdef __cplusplus
}
#endif
#endif

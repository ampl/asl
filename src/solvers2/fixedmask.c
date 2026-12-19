/* Contributed by Sergei Bochkanov, 2026.
 * mask_fwd is adapted from the instruction walk in sphes.c, which
 * starts with the following copyright notice. */
/*******************************************************************
Copyright (C) 2017, 2018, 2019, 2020 AMPL Optimization, Inc.; written by David M. Gay.

Permission to use, copy, modify, and distribute this software and its
documentation for any purpose and without fee is hereby granted,
provided that the above copyright notice appear in all copies and that
both that the copyright notice and this permission notice and warranty
disclaimer appear in supporting documentation.

The author and AMPL Optimization, Inc. disclaim all warranties with
regard to this software, including all implied warranties of
merchantability and fitness.  In no event shall the author be liable
for any special, indirect or consequential damages or any damages
whatsoever resulting from loss of use, data or profits, whether in an
action of contract, negligence or other tortious action, arising out
of or in connection with the use or performance of this software.
*******************************************************************/

#include <stdint.h>
#include <math.h>
#include "asl_pfgh.h"
#include "fixedmask.h"
#include "opno2.h"

#ifdef __cplusplus
extern "C" {
#endif

 void
mask_edge_ASL(FixedMask *m, int dst, int src)
{
	MaskOp *op;

	if (dst == src)
		return;
	if (m->nops == m->capacity) {
		if (m->capacity > SIZE_MAX / (2*sizeof(MaskOp)))
			memfailure_ASL("setfixedmask", "too many dependencies", m->nops);
		m->capacity = m->capacity ? 2*m->capacity : 64;
		m->ops = (MaskOp*)Realloc(m->ops, m->capacity * sizeof(MaskOp));
		}
	op = m->ops + m->nops++;
	op->dst = dst;
	op->src = src < 0 ? -1 : src;
	}

/* Zero means unknown. Only a proven inactive operand can suppress a
 * derivative. Combining inactive and active by bitwise OR gives active. */
 enum { MaskInactive = 1, MaskActive = 3 };

/* The evaluators (eval1.c for fg, eval2.c for pfgh) ask this at the
 * points where an operation has a finite value but an infinite or
 * undefined local derivative, and only there:
 *
 *   sqrt(u)                 u = 0          first and second
 *   asin(u), acos(u)        u = -1, u = 1  first and second
 *   acosh(u)                u = 1          first and second
 *   pow(u,p), signpow(u,p)  u = 0, 0<p<1   first and second in u, mixed
 *   pow(u,p), signpow(u,p)  u = 0, 1<p<2   second in u (pfgh)
 *   pow(u,p)                u < 0, p an inactive finite integer:
 *                                          integer power in u; the
 *                                          partials in p are zero
 *   atan2(u,v)              u = v = 0      all, if both inactive
 *
 * If the operand is inactive, it depends on fixed variables only, so
 * its partials multiply only fixed directions; the free entries do not
 * use them, and they are set to zero. These are the singular points
 * of the operations that have a value there; the other operations
 * either have finite partials wherever they have a value, or (log at
 * 0, a negative base with a real exponent) have no value, which is an
 * evaluation error with or without a mask. Overflow at regular points
 * and errors of imported functions are not covered. */
 int
inactive_ew_ASL(EvalWorkspace *ew, int offset)
{
	FixedMask *m = ew->fixedmask;

	return m && m->enabled && (offset < 0 || m->active[offset] == MaskInactive);
	}

/* A negative base is differentiable in the base alone when the
 * exponent stays at a finite integer. The value was checked first. */
 int
fixed_exponent_ASL(EvalWorkspace *ew, int offset, real p)
{
	return inactive_ew_ASL(ew, offset) && fabs(p) < Infinity && p == floor(p);
	}

/* Record the dependency pairs of the forward derivative instructions
 * of pfgh_read, from o through the instruction that starts at oend
 * (inclusive end, as for hv_fwd in sphes.c, whose walk this follows).
 * Operand and result indices are offsets in real units, including the
 * operands of copies between branches.
 *
 * Why the list is complete: every instruction that gives a slot a
 * value with a derivative is in this stream, and each one records an
 * edge from every operand with a derivative to its result: binary
 * operations (from one or both operands, as the 01, 10 and 2 forms
 * say), unary ones, sums, imported functions (one edge per argument
 * with a derivative) and piecewise-linear terms. Both branches of an
 * if and every candidate of min and max are visited, so the result
 * depends on all of them whatever the numbers choose. Instructions
 * without a derivative (the value of floor(x), a comparison, a string
 * argument) are not followed: a derivative cannot pass through them,
 * which is why pfgh can be less conservative than fg (section 2.9).
 * OPVARREF needs no edge: it names a variable operand of min or max,
 * which is a slot with its own activity. OPGOTOMM, which the numerical
 * sweeps of pshvprod.c use to return from the chosen candidate, is
 * never reached here: the min/max case takes the edges of all its
 * candidates (mmp->d) and steps over the OPGOTOMM after the candidate
 * table (mmpe + 2), and the OPGOTO2 that ends a candidate's code is
 * followed through its second target, the rest of the stream.
 *
 * Jumps: the walk follows the order of the stream, which is the order
 * of evaluation, so every slot is defined before it is used (see
 * setfixedmask_ew_ASL). A null target ends the stream, as in hv_fwd
 * of pshvprod.c; the reader leaves none inside a range, but the test
 * keeps a damaged stream from being followed. */
 static void
mask_fwd(int *o, int *oend, FixedMask *m)
{
	Condptrs *cp;
	Minmaxptrs *mmp, *mmpe;
	int *d, *de, k, *o0, *o1, **pop;
	tfinfo **ptfi, *tfi;

	for(;;) {
		o0 = o;
		switch(*o) {
		case OPRET:
			return;

		case OP_GOTO:
		case OP_NEXTBLK:
		case OPGOTOF:
		case OPGOTOF2n:
			if (!(o = *(int**)(o+1)))
				return;
			continue;
		case OPGOTO2:
		case OPGOTOF2:
			if (!(o = ((int**)(o+1))[1]))
				return;
			continue;
#ifdef X64_bit_pointers
		case OP_GOTOalign:
		case OP_NEXTBLKalign:
		case OPGOTOFalign:
		case OPGOTOF2nalign:
			if (!(o = *(int**)(o+2)))
				return;
			continue;
		case OPGOTO2align:
		case OPGOTOF2align:
			if (!(o = ((int**)(o+2))[1]))
				return;
			continue;
		case OPGOTOBalign:
			++o;
#endif
			/* fall through */
		case OPGOTOB:
			pop = (int**)(o+1);
			o = (int*)&pop[1];
			break;
		case OPVARREF:
			o += 3;
			break;

		/* A string argument of an imported function (sel("sq", x*y)):
		 * the reader puts it into this stream without a jump around it
		 * (issue 47, part 2). It has no operand and no derivative. */
		case n_OPHOL:
			o += o[2];
			break;

		case OPPLUS01:
		case OPMINUS01:
		case OPDIV01:
		case OPMULT01:
		case nOPPOW01:
		case nOPsignpow01:
		case nOPREM01:
		case OP_atan201:
			o1 = o + 5;
			goto right;
#ifdef X64_bit_pointers
		case OPLESS01align:
			o1 = o + 6 + 2*sizeof(derpblock*)/sizeof(int);
			goto right;
#endif
		case nOPLESS01:
			o1 = o + 5 + 2*sizeof(derpblock*)/sizeof(int);
 right:
			mask_edge_ASL(m, o[2], o[4]);
			o = o1;
			break;

		case OPPLUS2:
		case OPMINUS2:
		case OPMULT2:
		case n_OPPOW2:
		case n_OPsignpow2:
		case OP_atan22:
		case OPDIV2:
		case nOPREM2:
			o1 = o + 5;
			goto both;
#ifdef X64_bit_pointers
		case OPLESS2align:
			o1 = o + 6 + 2*sizeof(derpblock*)/sizeof(int);
			goto both;
#endif
		case nOPLESS2:
			o1 = o + 5 + 2*sizeof(derpblock*)/sizeof(int);
 both:
			mask_edge_ASL(m, o[2], o[4]);
			goto left;

		case OPUMINUS1:
		case OPCOPY1a:
		case OPCOPY1:
		case OP_2POW1:
		case OP_2signpow1:
		case n_OPABS1:
		case OP_acos1:
		case OP_acosh1:
		case OP_asin1:
		case OP_asinh1:
		case OP_atan1:
		case OP_atanh1:
		case OP_cos1:
		case OP_cosh1:
		case OP_exp1:
		case OP_log101:
		case OP_log1:
		case OP_logistic1:
		case OP_sin1:
		case OP_sinh1:
		case OP_sqrt1:
		case OP_tan1:
		case OPtanh1:
			o1 = o + 4;
			goto left;
#ifdef X64_bit_pointers
		case OPLESS10align:
			o1 = o + 6 + 2*sizeof(derpblock*)/sizeof(int);
			goto left;
		case OPCPOW1align:
		case OPCsignpow1align:
			o1 = o + 5 + sizeof(real)/sizeof(int);
			goto left;
		case OP_PLTERM1align:
			o1 = o + 5 + sizeof(plterm*)/sizeof(int);
			goto left;
#endif
		case nOPLESS10:
			o1 = o + 5 + 2*sizeof(derpblock*)/sizeof(int);
			goto left;
		case nOPCPOW1:
		case nOPCsignpow1:
			o1 = o + 4 + sizeof(real)/sizeof(int);
			goto left;
		case n_OPPLTERM1:
			o1 = o + 4 + sizeof(plterm*)/sizeof(int);
			goto left;
		case OPMINUS10:
		case OPPLUS10:
		case nOPPOW1i:
		case nOPsignpow1i:
		case OPDIV10:
		case OPMULT10:
		case nOPREM10:
		case nOPPOW10:
		case nOPsignpow10:
		case OP_atan210:
			o1 = o + 5;
 left:
			mask_edge_ASL(m, o[2], o[3]);
			o = o1;
			break;

#ifdef X64_bit_pointers
		case OPMINLISTalign:
		case OPMAXLISTalign:
			o1 = o + 5;
			goto extrema;
#endif
		case OPMINLIST1:
		case OPMAXLIST1:
			o1 = o + 4;
alignarg(extrema:)
			mmp = (Minmaxptrs*)(o1 + o[3]);
			mmpe = mmp + o[3];
			for(; mmp < mmpe; ++mmp)
				if (mmp->d >= 0)
					mask_edge_ASL(m, o[2], mmp->d);
			o = (int*)mmpe + 2;
			break;

#ifdef X64_bit_pointers
		case OPIF1align:
		case OPIF11align:
		case OPIF12align:
		case OPIF13align:
			cp = (Condptrs*)&o[6];
			goto more_if;
#endif
		case nOPIF1:
		case nOPIF11:
		case nOPIF12:
		case nOPIF13:
			cp = (Condptrs*)&o[5];
alignarg(more_if:)
			/* Both branches can copy into the same result slot. */
			/* A branch that starts at OPRET has only its copy (cp.b): */
			/* the test of hv_fwd in sphes.c.  pfgh_read now starts */
			/* every branch with derivatives at its code or its copy, */
			/* so the test only guards against a change of the reader. */
			for(k = 0; k < 2; ++k)
				if (cp[k].bder >= 0) {
					o1 = cp[k].f;
					if (*o1 == OPRET)
						o1 = cp[k].b;
					mask_fwd(o1, cp[k].b, m);
					}
			o = *(int**)&cp[2];
			break;

		case OPSUMLIST1:
			o1 = o + 4;
			o = o1 + o[3];
			while(o1 < o)
				mask_edge_ASL(m, o0[2], *o1++);
			break;

#ifdef X64_bit_pointers
		case OP_FUNCALL1align:
			ptfi = (tfinfo**)(o+4);
			goto more_func;
#endif
		case OP_FUNCALL1:
			ptfi = (tfinfo**)(o+3);
alignarg(more_func:)
			tfi = *ptfi;
			for(d = tfi->doff, de = d + 2*tfi->nd; d < de; d += 2)
				mask_edge_ASL(m, o[2], *d);
			o = (int*)&ptfi[1] + tfi->n;
			break;

		default:
			/* An internal error: a reader emitted an instruction this
			 * walk does not know. exit is mainexit_ASL (asl.h). */
			fprintf(Stderr, "\nUnexpected opno %d in mask_fwd()\n", *o);
			fflush(Stderr);
			exit(1);
		}
		if (o0 == oend)
			return;
		}
	}

/* Variables, linear arguments and defined variables are Varval records. */
 static int
mask_var(int i)
{
	return i * (sizeof(Varval) / sizeof(real));
	}

 static void
mask_common(FixedMask *m, cexp *c, int dst)
{
	linarg *la;
	linpart *L;
	int *o;
	uint i;

	if (c->o.f) {
		mask_fwd(c->o.f, c->o.b, m);
		mask_edge_ASL(m, dst, c->o.b[2]);
		}
	else if ((o = c->o.e) && *o == OPRET)
		mask_edge_ASL(m, dst, o[1]);
	if ((la = c->la))
		mask_edge_ASL(m, dst, mask_var(la->u.v));
	else if ((L = c->lp))
		for(i = 0; i < L->n; ++i)
			mask_edge_ASL(m, dst, mask_var(L->lc[i].varno));
	}

 static void
mask_terms(FixedMask *m, Psbinfo *pi)
{
	psb_elem *b;

	for(b = pi->b; b != pi->be; ++b)
		if (b->o.f)
			mask_fwd(b->o.f, b->o.b, m);
	}

 static void
mask_func(FixedMask *m, ps_func *f)
{
	psg_elem *g;
	int i;

	mask_terms(m, &f->pi);
	for(g = f->g; g != f->ge; ++g) {
		mask_terms(m, &g->pi);
		for(i = 0; i < g->nov; ++i)
			mask_edge_ASL(m, g->gm, mask_var(g->ov[i]));
		/* Each unary result has the structural support of the input. */
		for(i = 0; i < g->nu; ++i)
			mask_edge_ASL(m, g->g.i[i], g->gm);
		}
	}

/* pfgh: the linear arguments (each a linear form of variables), then
 * the defined variables in the order dv_comp_ASL computes them, then
 * the objectives and constraints with their nonlinear groups. This is
 * the evaluation order, so one replay of the list suffices. */
 static void
mask_compile2(ASL_pfgh *asl, FixedMask *m)
{
	cexp *c;
	int i, j, dst;
	linarg *la;
	ograd *og;

	for(la = asl->P.lalist; la; la = la->lnext)
		for(j = 0; j < la->nnz; ++j)
			mask_edge_ASL(m, mask_var(la->u.v), mask_var(la->ov[j]));
	/* Follow dv_comp_ASL order, including split defined variables. */
	for(i = 0; i < asl->P.ncom; ++i) {
		for(j = 0; j < asl->P.ndvsp[i]; ++j) {
			c = cexps + asl->P.dvsp0[i] + j;
			mask_common(m, c, mask_var(c->varno));
			}
		c = cexps + i;
		dst = mask_var(asl->i.defvar0 + i);
		mask_common(m, c, dst);
		if (!c->db && !c->lp)
			for(og = asl->P.dv[i].ll; og; og = og->next)
				if (og->varno >= 0)
					mask_edge_ASL(m, dst, mask_var(og->varno));
		}
	for(i = 0; i < asl->i.nlo0; ++i)
		mask_func(m, asl->P.ops + i);
	for(i = 0; i < asl->i.nlc0; ++i)
		mask_func(m, asl->P.cps + i);
	}

 static FixedMask *
mask_compile(EvalWorkspace *ew)
{
	ASL *asl = ew->asl;
	FixedMask *m = (FixedMask*)M1zapalloc(sizeof(FixedMask));

	if (asl->i.ASLtype == ASL_read_fg)
		mask_compile1_ASL(ew, m);
	else
		mask_compile2((ASL_pfgh*)asl, m);
	if (m->nops) {
		m->ops = (MaskOp*)Realloc(m->ops, m->nops * sizeof(MaskOp));
		M1record(m->ops);
		}
	m->nslots = asl->i.wlen / sizeof(real);
	m->active = (unsigned char*)M1alloc(m->nslots + 1 + n_var) + 1;
	m->fixed = m->active + m->nslots;
	m->active[-1] = MaskInactive;
	m->list = (int*)M1alloc(n_var * sizeof(int));
	return m;
	}

/* Compare a new mask with the stored one. Return 2 for the same bytes,
 * 1 for the same fixed set in other nonzero bytes, 0 otherwise. */
 static int
mask_same(ASL *asl, FixedMask *m, const unsigned char *fixed)
{
	int i;

	if (!memcmp(m->fixed, fixed, n_var))
		return 2;
	for(i = 0; i < n_var; ++i)
		if ((m->fixed[i] == 0) != (fixed[i] == 0))
			return 0;
	return 1;
	}

/* Store a new fixed set and replay the dependency list. Variables get
 * their activity first; then each pair in evaluation order. One pass
 * suffices because the list follows the evaluation order: a defined
 * variable is computed before its uses, and within a function each
 * instruction comes after the instructions that compute its operands,
 * so a slot's activity is final before any pair reads it.
 * A slot that several instructions write (a result shared by the two
 * branches of an if, a reused temporary) gets the OR of all of them:
 * MaskInactive | MaskActive == MaskActive, so it is inactive only if
 * every definition is, whichever one the numbers choose. A source
 * with no pair before it (0, unknown) counts as active. */
 static void
mask_replay(ASL *asl, FixedMask *m, const unsigned char *fixed)
{
	MaskOp *op, *ope;
	unsigned char *a;
	int i, stride, *vm;

	memcpy(m->fixed, fixed, n_var);
	m->nfixed = 0;
	for(i = 0; i < n_var; ++i)
		if (fixed[i])
			m->list[m->nfixed++] = i;
	a = m->active;
	memset(a, 0, m->nslots);
	vm = asl->i.vmap;
	stride = asl->i.ASLtype == ASL_read_fg ? 1 : mask_var(1);
	for(i = 0; i < n_var; ++i)
		a[stride * (vm ? vm[i] : i)] = fixed[i] ? MaskInactive : MaskActive;
	for(op = m->ops, ope = op + m->nops; op < ope; ++op)
		a[op->dst] |= a[op->src] == MaskInactive ? MaskInactive : MaskActive;
	}

/* A change that affects derivatives: point-dependent results, cached
 * Hessians and pending derivative errors go; the next evaluation, also
 * at the same x, computes them again (xp_invalidate_ASL). */
 static void
mask_invalidate(EvalWorkspace *ew, FixedMask *m, int enabled, int flags)
{
	m->enabled = enabled;
	m->zero = enabled ? flags & ASL_fixed_zero : 0;
	xp_invalidate_ASL(ew);
	}

 void
setfixedmask_ew_ASL(EvalWorkspace *ew, const unsigned char *fixed, int flags)
{
	ASL *asl;
	FixedMask *m;
	int i, same;

	asl = ew->asl;
	if (asl->i.ASLtype != ASL_read_fg)
		ASL_CHECK(asl, ASL_read_pfgh, "setfixedmask");
	if (fixed) {
		for(i = 0; i < n_var; ++i)
			if (fixed[i])
				break;
		if (i == n_var)
			fixed = 0;	/* all free: the empty set */
		}
	m = ew->fixedmask;
	if (!fixed) {
		if (m && m->enabled)
			mask_invalidate(ew, m, 0, 0);
		return;
		}
	if (m && (same = mask_same(asl, m, fixed))) {
		/* The same fixed set: keep the activity array. Only a mask
		 * that was cleared changes the derivatives; a change of
		 * flags changes only the caller's outputs. */
		if (same == 1)
			memcpy(m->fixed, fixed, n_var);
		if (!m->enabled)
			mask_invalidate(ew, m, 1, flags);
		else
			m->zero = flags & ASL_fixed_zero;
		return;
		}
	if (!m)
		ew->fixedmask = m = mask_compile(ew);
	mask_replay(asl, m, fixed);
	mask_invalidate(ew, m, 1, flags);
	}

/* The helpers below change caller outputs only: cached derivatives,
 * structural nonzeros and index arrays stay. They assign zero even
 * over NaN and Inf.
 * Index spaces: fixed[] and list[] are in x order, that of the
 * caller's x, gradients and dense rows. The internal variable numbers
 * (cgrad and ograd varno, Hessian rows and columns) differ from it only
 * by asl->i.vmap (objective replacement, ASL_cc_simplify), and vmap
 * moves linear variables only. fixed_row_ASL maps Jacobian entries
 * back with the inverse map, since a linear variable has a Jacobian
 * entry. The Hessian helpers index fixed[] directly: a nonlinear
 * variable has the same number in both orders, and the Hessian rows
 * and columns of a linear variable, moved or not, are zero anyway. */

/* The direction of a Hessian-vector product with its fixed components
 * set to zero, so that the free part of the product is the free-free
 * block times the free part of p whatever p holds in fixed positions:
 * a cross term would otherwise mix regular partials, which are
 * kept, with singular ones, which the mask sets to zero. */
 const real *
fixed_direction_ASL(EvalWorkspace *ew, const real *p)
{
	ASL *asl = ew->asl;
	FixedMask *m = ew->fixedmask;
	int k;

	if (!m || !m->enabled || !p)
		return p;
	if (!m->p)
		m->p = (real*)M1alloc(n_var * sizeof(real));
	memcpy(m->p, p, n_var * sizeof(real));
	for(k = 0; k < m->nfixed; ++k)
		m->p[m->list[k]] = 0.;
	return m->p;
	}

 void
fixed_vector_ASL(EvalWorkspace *ew, real *v)
{
	FixedMask *m = ew->fixedmask;
	int k;

	for(k = 0; k < m->nfixed; ++k)
		v[m->list[k]] = 0.;
	}

/* congrd_mode 0: a dense row; 1: the row's nonzeros in the order of
 * its cgrad list; 2: positions goff of the Jacobian. */
 void
fixed_row_ASL(EvalWorkspace *ew, real *v, cgrad *gr, int mode)
{
	ASL *asl = ew->asl;
	const unsigned char *fixed = ew->fixedmask->fixed;
	int *vmi, k;

	if (!mode) {
		fixed_vector_ASL(ew, v);
		return;
		}
	vmi = asl->i.vmap ? get_vminv_ASL(asl) : 0;
	for(k = 0; gr; gr = gr->next, ++k)
		if (fixed[vmi ? vmi[gr->varno] : gr->varno])
			v[mode == 1 ? k : gr->goff] = 0.;
	}

/* An n by n matrix with leading dimension ld (fullhes), or the packed
 * upper triangle (ld = 0, duthes). n is the matrix's own dimension,
 * max(c_vars, o_vars), which can be less than n_var: ASL_cc_simplify
 * raises n_var, and a caller may lower c_vars and o_vars. Fixed
 * variables at n or beyond have no row or column in H. */
 void
fixed_dense_ASL(EvalWorkspace *ew, real *H, int n, fint ld)
{
	FixedMask *m = ew->fixedmask;
	int i, j, k;
	real *p;

	for(k = 0; k < m->nfixed; ++k) {
		if ((i = m->list[k]) >= n)
			break;	/* the list is in increasing order */
		if (ld) {
			p = H + (size_t)i*ld;
			for(j = 0; j < n; ++j)
				p[j] = H[(size_t)j*ld+i] = 0.;
			}
		else {
			p = H + (size_t)i*(i+1)/2;
			for(j = 0; j <= i; ++j)
				p[j] = 0.;
			for(j = i+1; j < n; ++j)
				H[(size_t)j*(j+1)/2+i] = 0.;
			}
		}
	}

/* sphes: column i of the stored triangle holds rows hrownos[k]. */
 void
fixed_sparse_ASL(EvalWorkspace *ew, real *H, SputInfo *spi)
{
	ASL *asl = ew->asl;
	const unsigned char *fixed = ew->fixedmask->fixed;
	size_t k, end, *col = spi->hcolstartsZ;
	int i, f = Fortran;

	for(i = 0; i < n_var; ++i) {
		end = col[i+1] - f;
		for(k = col[i] - f; k < end; ++k)
			if (fixed[i] || fixed[spi->hrownos[k] - f])
				H[k] = 0.;
		}
	}

/* hvcomps: entry k belongs to the k-th variable of the row's cgrad
 * list (co >= 0) or of the objective's ograd list; nz may be less than
 * the length of the list. */
 void
fixed_product_ASL(EvalWorkspace *ew, real *hv, varno_t nz, cgrad *cg, ograd *og)
{
	const unsigned char *fixed = ew->fixedmask->fixed;
	varno_t k;

	if (cg) {
		for(k = 0; cg && k < nz; cg = cg->next, ++k)
			if (fixed[cg->varno])
				hv[k] = 0.;
		}
	else
		for(k = 0; og && k < nz; og = og->next, ++k)
			if (fixed[og->varno])
				hv[k] = 0.;
	}

#ifdef __cplusplus
}
#endif

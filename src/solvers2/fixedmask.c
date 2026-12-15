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

/* Decode the forward derivative instructions once, independent of the
 * numerical and sparsity sweeps. Operand and result indices are offsets
 * in real units, including the operands of copies between branches. */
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
			o = *(int**)(o+1);
			continue;
		case OPGOTO2:
		case OPGOTOF2:
			o = ((int**)(o+1))[1];
			continue;
#ifdef X64_bit_pointers
		case OP_GOTOalign:
		case OP_NEXTBLKalign:
		case OPGOTOFalign:
		case OPGOTOF2nalign:
			o = *(int**)(o+2);
			continue;
		case OPGOTO2align:
		case OPGOTOF2align:
			o = ((int**)(o+2))[1];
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
	return m;
	}

 void
setfixedmask_ew_ASL(EvalWorkspace *ew, const unsigned char *fixed, int flags)
{
	ASL *asl;
	FixedMask *m;
	MaskOp *op;
	unsigned char *a;
	int i, stride, *vm;
	size_t k;

	asl = ew->asl;
	if (asl->i.ASLtype != ASL_read_fg)
		ASL_CHECK(asl, ASL_read_pfgh, "setfixedmask");
	m = ew->fixedmask;
	if (m && fixed) {
		/* Retain both the program and the last nonempty activity array
		 * across clears. A policy change affects only caller outputs. */
		if (!memcmp(m->fixed, fixed, n_var))
			goto same;
		for(i = 0; i < n_var; ++i)
			if ((m->fixed[i] == 0) != (fixed[i] == 0))
				break;
		if (i == n_var) {
			memcpy(m->fixed, fixed, n_var);
 same:
			m->zero = flags & ASL_fixed_zero;
			if (!m->enabled) {
				m->enabled = 1;
				xp_invalidate_ASL(ew);
				}
			return;
			}
		}
	if (fixed) {
		for(i = 0; i < n_var; ++i)
			if (fixed[i])
				break;
		if (i == n_var)
			fixed = 0;
		}
	if (!fixed) {
		if (m && m->enabled) {
			m->enabled = m->zero = 0;
			xp_invalidate_ASL(ew);
			}
		return;
		}
	if (!m)
		ew->fixedmask = m = mask_compile(ew);
	xp_invalidate_ASL(ew);
	memcpy(m->fixed, fixed, n_var);
	a = m->active;
	memset(a, 0, m->nslots);
	vm = asl->i.vmap;
	stride = asl->i.ASLtype == ASL_read_fg ? 1 : mask_var(1);
	for(i = 0; i < n_var; ++i)
		a[stride * (vm ? vm[i] : i)] = fixed[i] ? MaskInactive : MaskActive;
	/* Every definition precedes its uses. A missing input is active.
	 * Accumulate instead of overwriting when alternatives share a slot. */
	for(k = 0, op = m->ops; k < m->nops; ++k, ++op)
		a[op->dst] |= a[op->src] == MaskInactive ? MaskInactive : MaskActive;
	m->enabled = 1;
	m->zero = flags & ASL_fixed_zero;
	}

/* Project caller outputs only. Keep cached derivatives, structural
 * nonzeros and index arrays intact. Assign zero even for NaN and Inf. */
 void
fixed_vector_ASL(EvalWorkspace *ew, real *v)
{
	ASL *asl = ew->asl;
	const unsigned char *fixed = ew->fixedmask->fixed;
	int i;

	for(i = 0; i < n_var; ++i)
		if (fixed[i])
			v[i] = 0.;
	}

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

/* A zero leading dimension denotes the packed upper triangle. */
 void
fixed_dense_ASL(EvalWorkspace *ew, real *H, int n, fint ld)
{
	const unsigned char *fixed = ew->fixedmask->fixed;
	int i, j;
	real *p;

	for(i = 0; i < n; ++i)
		if (fixed[i]) {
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

/* hvcomps permits a separate capacity and an omitted index array. */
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

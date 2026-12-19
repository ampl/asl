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

#include "jacpdim.h"
#include "fixedmask.h"
#include "opno2.h"

#ifdef __cplusplus
extern "C" {
#endif
#ifdef X64_bit_pointers
#define alignarg(x) x
#else
#define alignarg(x)
#endif

#ifdef NO_PTHREADS
#define PTHREADS(x)
#define pthread_mutex_lock(t) /*nothing*/
#define pthread_mutex_unlock(t) /*nothing*/
#else
#define PTHREADS(x) x
#endif

#ifdef MULTIPLE_THREADS
/* Threaded Hessian-vector products (hesvecth > 1).  They are threaded */
/* only when every range has a Hessian stored by hvinit and current */
/* (hv_stale), so a product only reads the caller's workspace: all */
/* threads share it, each with a small private scratch and, except */
/* thread 0 (the caller's), a private result vector, which the threads */
/* then add into hv together (hv_reduce).  The ranges and the */
/* constraints are split once into m contiguous slices of about equal */
/* estimated work (hv_cuts), for OpenMP and pthreads alike: no hand-out */
/* during a product, and for a fixed m the product does not depend on */
/* the scheduling of the threads.  The slices are recomputed when m */
/* or the model's sizes change (suf_sos removes variables and */
/* constraints, also after the first products; the per-thread arrays */
/* are made again if n_var grows, which no known caller does after a */
/* product). */
/* A ParHvInfo block belongs to one EvalWorkspace (ew->parhvinfo) and */
/* lives until ASL_free (M1alloc), as do its per-thread arrays (a block */
/* ParHvThr for each larger m or n_var).  It is made on the first */
/* product that could be threaded (hesvecth > 1, two ranges or more, */
/* all with current stored Hessians), also when the size threshold */
/* then keeps it serial; the ParHvThr on the first threaded product. */
 typedef struct {
	ParHvInfo *tp;		/* the shared block */
	int tno;		/* slice number, 0 = the caller's */
	} Thparshv1;

 typedef struct {
	int mmax;		/* number of threads allocated for */
	int m;			/* number of slices of rcut and ccut */
	int nvmax;		/* length of the hvt[t] allocated for */
	int *rcut, *ccut;	/* slice t: ranges rv[rcut[t] .. rcut[t+1]-1], */
				/* constraints ccut[t] .. ccut[t+1]-1 */
	real **hvt;		/* hvt[t], 1 <= t < mmax: private results, */
				/* all zero between products */
	real **scr;		/* scr[t]: scratch of 2*dmax; hvt[t] and */
				/* scr[t] start on cache lines of their own */
				/* (HV_LINE), so threads do not write into */
				/* one line: on models of many small ranges */
				/* that cost 10-25 % with 4 threads */
	Thparshv1 *tpv1;
	PTHREADS(pthread_t *T;)
	} ParHvThr;

struct ParHvInfo {
	ASL_pfgh *asl;
	range **rv;		/* the nr ranges, in ihi order */
	ParHvThr *th;		/* 0 until a threaded product */
	real rwork;		/* estimated work of all ranges, */
	real cwork;		/* of all constraint groups (hv_cwork) */
	int nr;
	int nvar, ncon;		/* n_var and n_con when cwork and the */
				/* slices were computed */
	int dmax;		/* max over ranges of min(n, nv) */
	/* this product's arguments, set on every call (#69) */
	const real *p;
	const real *y;		/* 0 when there are no constraint */
				/* groups to do (y or ncongroups 0) */
	real *W;		/* ew->w, read only during the product */
	real *hv;
	};
extern void wk_init_ASL(real*, int*, real);
#endif

 static void
hv_fwd(int *o, real *w)
{
	Condptrs *cp;
	Eresult *L, *R, *r;
	Minmaxptrs *mmp;
	int *d, *de, k, *o1, **pop;
	plterm **pp;
	real dO, *rp;
	tfinfo **ptfi, *tfi;
	void **v;

 top:
	for(;;) {
		switch(*o) {

		case OPRET:
			return;

		case OP_GOTO:
		case OP_NEXTBLK:
		case OPGOTO2:
		case OPGOTOF:
		case OPGOTOF2:
		case OPGOTOF2n:
			if (!(o = *(int**)(o+1)))
				return;
			continue;

		case OPGOTOMM:
			r = (Eresult*)(rp = w + o[1]);
			mmp = *(Minmaxptrs**)&rp[4];
			if ((k = mmp->d) >= 0) {
				L = (Eresult*)(w + k);
				r->dO = L->dO;
				}
			else
				r->dO = 0;
			o += 2;
			break;

/*		case Hv_timesR:	*/
		case OPMULT01:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			r->dO = R->dO * L->O;
			o += 5;
			break;

/*		case Hv_binaryR:*/
		case OPDIV01:
		case nOPPOW01:
		case nOPsignpow01:
		case nOPREM01:
		case OP_atan201:
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			r->dO = R->dO * r->dL;
			o += 5;
			break;

#ifdef X64_bit_pointers
		case OP_GOTOalign:
		case OP_NEXTBLKalign:
		case OPGOTO2align:
		case OPGOTOFalign:
		case OPGOTOF2align:
		case OPGOTOF2nalign:
			if (!(o = *(int**)(o+2)))
				return;
			continue;

		case OPLESS01align:
			o1 = o + 6 + 2*sizeof(derpblock*)/sizeof(int);
			goto more_OPLESS01;
#endif
		case nOPLESS01:
			o1 = o + 5 + 2*sizeof(derpblock*)/sizeof(int);
alignarg(more_OPLESS01:)
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			r->dO = R->dO * r->dL;
			o = o1;
			break;

/*		case Hv_timesLR:*/
		case OPMULT2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			r->dO = L->dO*R->O + R->dO*L->O;
			o += 5;
			break;

/*		case Hv_binaryLR:*/
		case n_OPPOW2:
		case n_OPsignpow2:
		case OP_atan22:
		case OPDIV2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			r->dO = L->dO*r->dL + R->dO*r->dR;
			o += 5;
			break;

		/* x mod y: the derivative is 1 w.r.t. x and r->dL w.r.t. y */
		/* (eval2.c stores d/dy in dL; the reader's derps use 1 and dL) */
		case nOPREM2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			r->dO = L->dO + R->dO*r->dL;
			o += 5;
			break;

#ifdef X64_bit_pointers
		case OPLESS2align:
			o1 = o + 6 + 2*sizeof(derpblock*)/sizeof(int);
			goto more_OPLESS2;
#endif
		case nOPLESS2:
			o1 = o + 5 + 2*sizeof(derpblock*)/sizeof(int);
alignarg(more_OPLESS2:)
			r = (Eresult*)(w + o[2]);	/* r->dR holds a derpblock* */
			L = (Eresult*)(w + o[3]);	/* nOPLESS2 uses r->dL2 instead of r->dR */
			R = (Eresult*)(w + o[4]);
			r->dO = L->dO*r->dL + R->dO*r->dL2;
			o = o1;
			break;

/*		case Hv_timesL:	*/
		case OPMULT10:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			r->dO = L->dO * R->O;
			o += 5;
			break;

/*		case Hv_unary:	*/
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
		case OP_log101:
		case OP_log1:
		case OP_logistic1:
		case OP_sin1:
		case OP_sinh1:
		case OP_sqrt1:
		case OP_tan1:
		case OPtanh1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = L->dO * r->dL;
			o += 4;
			break;

		case OP_exp1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = L->dO * r->O;
			o += 4;
			break;

		case OPDIV10:
		case nOPPOW1i:
		case nOPPOW10:
		case nOPsignpow1i:
		case nOPsignpow10:
		case OP_atan210:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = L->dO * r->dL;
			o += 5;
			break;

#ifdef X64_bit_pointers
		case OPLESS10align:
			o1 = o + 6 + 2*sizeof(derpblock*)/sizeof(int);
			goto more_OPLESS10;
#endif
		case nOPLESS10:
			o1 = o + 5 + 2*sizeof(derpblock*)/sizeof(int);
alignarg(more_OPLESS10:)
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = L->dO * r->dL;
			o = o1;
			break;

/*		case Hv_vararg:	*/
		case OPMINLIST1:
		case OPMAXLIST1:
#ifdef X64_bit_pointers
		case OPMINLISTalign:
		case OPMAXLISTalign:
#endif
			mmp = *(Minmaxptrs**)&w[o[2]+4];
			if (!(o = mmp->f))
				return;
			continue;

/*		case Hv_if:	*/
		case nOPIF1:
		case nOPIF11:
		case nOPIF12:
		case nOPIF13:
#ifdef X64_bit_pointers
		case OPIF1align:
		case OPIF11align:
		case OPIF12align:
		case OPIF13align:
#endif
			r = (Eresult*)(w + o[2]);
			r->dO = r->aO = r->adO = 0.;
			v = (void**)&w[o[4]];
			cp = (Condptrs*)v[1];
			o = cp->f;
			continue;

/*		case Hv_plterm:*/
#ifdef X64_bit_pointers
		case OP_PLTERM1align:
			pp = (plterm**)(o+5);
			goto more_plterm;
#endif
		case n_OPPLTERM1:
			pp = (plterm**)(o+4);
alignarg(more_plterm:)
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = r->dL * L->dO;
			o = (int*)&pp[1];
			break;

/*		case Hv_sumlist:	*/
		case OPSUMLIST1:
			r = (Eresult*)(w + o[2]);
			o1 = o + 4;
			o = o1 + o[3];
			dO = 0.;
			while(o1 < o) {
				if ((k = *o1++) >= 0) {
					L = (Eresult*)(w + k);
					dO += L->dO;
					}
				}
			r->dO = dO;
			break;

/*		case Hv_func:	*/
#ifdef X64_bit_pointers
		case OP_FUNCALL1align:
			ptfi = (tfinfo**)(o+4);
			goto more_func;
#endif
		case OP_FUNCALL1:
			ptfi = (tfinfo**)(o+3);
alignarg(more_func:)
			tfi = *ptfi;
			r = (Eresult*)(rp = w + o[2]);
			rp += 4;
			dO = 0.;
			for(d = tfi->doff, de = d + 2*tfi->nd; d < de; d += 2) {
				L = (Eresult*)(w + *d);
				dO += rp[d[1]] * L->dO;
				}
			r->dO = dO;
			o = (int*)&ptfi[1] + tfi->n;
			break;

/*		case Hv_negate:	*/
		case OPUMINUS1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = -L->dO;
			o += 4;
			break;

/*		case Hv_plusR:	*/
		case OPPLUS01:
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			r->dO = R->dO;
			o += 5;
			break;

/*		case Hv_plusL:	*/
		case OPPLUS10:
		case OPMINUS10:
		case nOPREM10:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = L->dO;
			o += 5;
			break;

/*		case Hv_plusLR:	*/
		case OPPLUS2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			r->dO = L->dO + R->dO;
			o += 5;
			break;

/*		case Hv_minusR:	*/
		case OPMINUS01:
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			r->dO = -R->dO;
			o += 5;
			break;

/*		case Hv_minusLR: */
		case OPMINUS2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			r->dO = L->dO - R->dO;
			o += 5;
			break;

		case OPCOPY1:
		case OPCOPY1a:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = L->dO;
			o += 4;
			break;

#ifdef X64_bit_pointers
		case OPCPOW1align:
		case OPCsignpow1align:
			rp = (real*)&o[5];
			goto moreOPCPOW1;
#endif
		case nOPCPOW1:
		case nOPCsignpow1:
			rp = (real*)&o[4];
alignarg(moreOPCPOW1:)
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			r->dO = r->dL * L->dO;
			o = (int*)&rp[1];
			break;

		case OPVARREF:
			o += 3;
			goto top;

#ifdef X64_bit_pointers
		case OPGOTOBalign:
			++o;
#endif
		case OPGOTOB:
			pop = (int**)(o+1);
			o = (int*)&pop[1];
			goto top;

		default:/*DEBUG*/
			fprintf(Stderr, "bad *o = %d in hv_fwd\n", *o);
			exit(1);
			r = 0; /* not reached */
		  }
		r->aO = r->adO = 0.;
		}
	}

 static void
func_back(int *o, real *w, tfinfo **ptfi)
{
	Eresult *r;
	int *d1, *d2, *de, *doff, *fh;
	real aO, adO, *g, *h, t;
	tfinfo *tfi;

	tfi = *ptfi;
	r = (Eresult*)(w + o[2]);
	g = (real*)r + 4;
	h = g + tfi->nr;
	doff = tfi->doff;
	fh = tfi->fh;
	aO = r->aO;
	adO = r->adO;
	de = doff + 2*tfi->nd;
	for(d1 = doff; d1 < de; d1 += 2) {
		r = (Eresult*)(w + *d1);
		r->adO += (t = g[d1[1]]) * adO;
		r->aO += t * aO;
		t = adO*r->dO;
		for(d2 = doff; d2 < de; d2 += 2) {
			r = (Eresult*)(w + *d2);
			r->aO += t * h[*fh++];
			}
		}
	}

/* The gradient part of func_back, for hfg_back: hfg_fwd neither
 * clears adO nor computes dO, so the Hessian terms of func_back would
 * use what an earlier Hessian computation, or nothing, left there. */
 static void
func_back1(int *o, real *w, tfinfo **ptfi)
{
	Eresult *r;
	int *d1, *de;
	real aO, *g;
	tfinfo *tfi;

	tfi = *ptfi;
	r = (Eresult*)(w + o[2]);
	g = (real*)r + 4;
	aO = r->aO;
	de = tfi->doff + 2*tfi->nd;
	for(d1 = tfi->doff; d1 < de; d1 += 2)
		((Eresult*)(w + *d1))->aO += g[d1[1]] * aO;
	}

 static void
funnel_back(EvalWorkspace *ew, cexp *c, Varval *v, real t)
{
	Varval *V;
	hes_fun *hf;
	int *vp, *vp1, *vpe;
	ograd *og;
	real *g, *h, *W;
	real aO, adO;

	W = ew->w;
	V = (Varval*)W;
	aO = v->aO = t;
	adO = v->adO;
	hf = c->hfun;
	if ((og = hf->og)) {
		do {
			v = V + og->varno;
			v->adO += (t = og->coef) * adO;
			v->aO += t*aO;
			}
			while((og = og->next));
		return;
		}
	g = W + hf->grdhes;
	h = g + hf->nd;
	vp = hf->vp;
	vpe = vp + hf->n;
	do {
		v = V + *vp++;
		v->adO += (t = *g++) * adO;
		v->aO += t*aO;
		t = adO * v->dO;
		vp1 = hf->vp;
		do V[*vp1++].aO += t * *h++;
		   while(vp1 < vpe);
		}
		while(vp < vpe);
	}

 static void
hv_back(int *o, real *w, real aO0, real adO0)
{
	Condptrs *cp;
	Eresult *r, *L, *R;
	Minmaxptrs *mmp;
	int k, *o1, *oe;
	real adO, t1, t2;
	void **v;

	if (!aO0 && !adO0)
		return;
	/* A defined variable without operations that have derivatives */
	/* (e.g. max(0.5, floor(x))) starts at the OPRET in front of its */
	/* ops: o[2] is not a cell then (cf. hv_back in sphes.c). */
	if (*o == OPRET || *o == nOPRETB)
		return;
	r = (Eresult*)(w + o[2]);
	r->aO = aO0;
	r->adO = adO0;
 top:
	for(;;) {
		switch(*o) {
		case OPRET:
		case nOPRETB:
			return;
#ifdef X64_bit_pointers
		  case OPGOTOBalign:
			++o;
#endif
		case OPGOTOB:
			o = *(int**)(o + 1);
			goto top;
/*		case Hv_binaryR: */
		case OPDIV01:
		case nOPPOW01:
		case nOPsignpow01:
		case OP_atan201:
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			R->adO += r->adO * r->dL;
			R->aO += r->aO * r->dL  +  r->adO * R->dO * r->dL2;
			break;

		/* piecewise linear in the variable right operand (o[4]) */
		case nOPLESS01:
		alignarg(case OPLESS01align:)
		case nOPREM01:
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			R->adO += r->adO * r->dL;
			R->aO += r->aO * r->dL;
			break;

/*		case Hv_binaryLR: */
		case n_OPPOW2:
		case n_OPsignpow2:
		case OP_atan22:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			adO = r->adO;
			L->adO += adO * r->dL;
			R->adO += adO * r->dR;
			t1 = adO * L->dO;
			t2 = adO * R->dO;
			L->aO  += r->aO*r->dL + t1*r->dL2 + t2*r->dLR;
			R->aO  += r->aO*r->dR + t1*r->dLR + t2*r->dR2;
			break;

		case OPDIV2:
			/* dL2 is used for dR2, */
			/* since the true dL2 vanishes */
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			adO = r->adO;
			L->adO += adO * r->dL;
			R->adO += adO * r->dR;
			t1 = adO * L->dO;
			t2 = adO * R->dO;
			L->aO  += r->aO*r->dL + t2*r->dLR;
			R->aO  += r->aO*r->dR + t1*r->dLR + t2*r->dL2;
			break;

		case nOPREM2:	/* d/dx = 1, d/dy = r->dL; see hv_fwd */
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			adO = r->adO;
			L->aO  += r->aO;
			R->aO  += r->aO*r->dL;
			L->adO += adO;
			R->adO += adO * r->dL;
			break;

		case nOPLESS2:
		alignarg(case OPLESS2align:)
			r = (Eresult*)(w + o[2]);	/* r->dR holds a derpblock* */
			L = (Eresult*)(w + o[3]);	/* nOPLESS2 uses r->dL2 instead of r->dR */
			R = (Eresult*)(w + o[4]);
			adO = r->adO;
			L->aO  += r->aO*r->dL;
			R->aO  += r->aO*r->dL2;
			L->adO += adO * r->dL;
			R->adO += adO * r->dL2;
			break;

/*		case Hv_unary: */
		case n_OPABS1:
		case nOPLESS10:
		alignarg(case OPLESS10align:)
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->adO += r->adO * r->dL;
			L->aO  += r->aO * r->dL;
			break;

/*		case Hv_unary: */
		case nOPCPOW1:
		alignarg(case OPCPOW1align:)
		case nOPPOW10:
		case nOPPOW1i:
		case nOPCsignpow1:
		alignarg(case OPCsignpow1align:)
		case nOPsignpow10:
		case nOPsignpow1i:
		case OP_acos1:
		case OP_acosh1:
		case OP_asin1:
		case OP_asinh1:
		case OP_atan1:
		case OP_atan210:
		case OP_atanh1:
		case OP_cos1:
		case OP_cosh1:
		case OP_log101:
		case OP_log1:
		case OP_logistic1:
		case OP_sin1:
		case OP_sinh1:
		case OP_sqrt1:
		case OP_tan1:
		case OPtanh1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->adO += r->adO * r->dL;
			L->aO  += r->aO * r->dL  +  r->adO * L->dO * r->dL2;
			break;

		case OP_exp1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->adO += r->adO * r->O;
			L->aO  += r->aO * r->O  +  r->adO * L->dO * r->O;
			break;

		case OP_2POW1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->adO += r->adO * r->dL;
			L->aO  += r->aO * r->dL  +  2. * r->adO * L->dO;
			break;

		/* signpow(L,2) = |L|*L: the second derivative is 2*sign(L) */
		case OP_2signpow1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->adO += r->adO * r->dL;
			L->aO  += r->aO * r->dL
				+ (L->O < 0. ? -2. : 2.) * r->adO * L->dO;
			break;

/*		case Hv_vararg:	*/
#ifdef X64_bit_pointers
		case OPMINLISTalign:
		case OPMAXLISTalign:
#endif
		case OPMINLIST1:
		case OPMAXLIST1:
			r = (Eresult*)(w + (k = o[2]));
			mmp = *(Minmaxptrs**)(w + k + 4);
			if ((k = mmp->d) >= 0) {
				L = (Eresult*)(w + k);
				L->aO += r->aO;
				L->adO += r->adO;
				}
			o = mmp->b;
			continue;

/*		case Hv_if:	*/
#ifdef X64_bit_pointers
		case OPIF1align:
		case OPIF11align:
		case OPIF12align:
		case OPIF13align:
#endif
		case nOPIF1:
		case nOPIF11:
		case nOPIF12:
		case nOPIF13:
			v = (void**)&w[o[4]];
			cp = (Condptrs*)v[1];
			o = cp->b;
			continue;

#ifdef X64_bit_pointers
		/* same operand layout as n_OPPLTERM1: only the plterm */
		/* pointer that follows is shifted for alignment */
		case OP_PLTERM1align:
#endif
		case n_OPPLTERM1:	/* second derivative 0: adO passes as aO */
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->aO += r->dL * r->aO;
			L->adO += r->dL * r->adO;
			break;

		case OPSUMLIST1:
			r = (Eresult*)(w + o[2]);
			t1 = r->aO;
			t2 = r->adO;
			o1 = o + 4;
			oe = o1 + o[3];
			while(o1 < oe) {
				if ((k = *o1++) >= 0) {
					L = (Eresult*)(w + k);
					L->aO += t1;
					L->adO += t2;
					}
				}
			break;

/*		case Hv_func: */
		case OP_FUNCALL1:
			func_back(o, w, (tfinfo**)(o+3));
			break;

#ifdef X64_bit_pointers
		case OP_FUNCALL1align:
			func_back(o, w, (tfinfo**)(o+4));
			break;
#endif

/*		case Hv_negate: */
		case OPUMINUS1:
			L = (Eresult*)(w + o[3]);
 neg_end:
			r = (Eresult*)(w + o[2]);
			L->aO -= r->aO;
			L->adO -= r->adO;
			break;

/*		case Hv_plusR: */
		case OPPLUS01:
			L = (Eresult*)(w + o[4]);
			goto plus_end;

/*		case Hv_plusL: */
		case OPPLUS10:
		case OPMINUS10:
		case nOPREM10:	/* x mod c: derivative 1 w.r.t. x, as in hv_fwd */
			L = (Eresult*)(w + o[3]);
 plus_end:
			r = (Eresult*)(w + o[2]);
			L->aO += r->aO;
			L->adO += r->adO;
			break;

/*		case Hv_plusLR: */
		case OPPLUS2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO += t1 = r->aO;
			L->adO += t2 = r->adO;
			R->aO += t1;
			R->adO += t2;
			break;

/*		case Hv_minusR: */
		case OPMINUS01:
			L = (Eresult*)(w + o[4]);
			goto neg_end;

/*		case Hv_minusLR: */
		case OPMINUS2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO += t1 = r->aO;
			L->adO += t2 = r->adO;
			R->aO -= t1;
			R->adO -= t2;
			break;

/*		case Hv_timesR: */
		case OPMULT01:
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			R->adO += r->adO * (t1 = w[o[3]]);
			R->aO += r->aO * t1;
			break;

/*		case Hv_timesL: */
		case OPDIV10:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->adO += r->adO * r->dL;
			L->aO  += r->aO * r->dL;
			break;

		case OPMULT10:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->adO += r->adO * R->O;
			L->aO  += r->aO * R->O;
			break;

/*		case Hv_timesLR: */
		case OPMULT2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			adO = r->adO;
			L->aO  += r->aO*R->O  +  adO * R->dO;
			R->aO  += r->aO*L->O  +  adO * L->dO;
			L->adO += adO * R->O;
			R->adO += adO * L->O;
			break;

		  case OPCOPY1:
		  case OPCOPY1a:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->adO += r->adO;
			L->aO += r->aO;
			break;

		  case OPVARREF:
		  case OP_PLTERM0align:
			break;

		  default:/*DEBUG*/
			fprintf(Stderr, "bad *o = %d in hv_back\n", *o);
			exit(1);
		  }
		o -= o[1];
		}
	}

 static void
hv_elem(psb_elem *b, real *w, real t)
	/* Seed the backward pass of element b with weight t.  An element */
	/* that is a single cell (perhaps a defined variable that other */
	/* functions or elements use too) accumulates.  Any other element */
	/* without derivative code does not depend on the variables (e.g. */
	/* max(0.5, floor(x)), count()) and contributes nothing; its ops */
	/* do not start with a cell index.  OPRET with a negative cell */
	/* returns a constant. */
{
	int *e;

	if ((e = b->o.f)) {
		hv_fwd(e, w);
		hv_back(b->o.b, w, 0., t);
		}
	else if ((e = b->o.e) && *e == OPRET && e[1] >= 0)
		((Varval*)&w[e[1]])->adO += t;
	}

 static void
hv_fwd0f(EvalWorkspace *ew, cexp *c, Varval *v, int usefun);

 static void
hv_fwd0(EvalWorkspace *ew, cexp *c, Varval *v)
{
	hv_fwd0f(ew, c, v, 1);
	}

 static void
hv_fwd0f(EvalWorkspace *ew, cexp *c, Varval *v, int usefun)
	/* usefun = 0: a defined variable with a funnel uses its own */
	/* derivative code, as one without a funnel does */
{
	ASL_pfgh *asl;
	Varval *V, *v1;
	hes_fun *hf;
	int i, *o, *ob, *vp, *vpe;
	linarg *la;
	lincoef *lc, *lce;
	linpart *L;
	ograd *og;
	real *g, *w, x;

	w = ew->w;
	V = (Varval*)w;
	v->aO = v->adO = 0;
	if ((hf = c->hfun) && (usefun || !c->o.f)) {
		x = 0;
		if ((og = hf->og))
			do x += og->coef * V[og->varno].dO;
			while((og = og->next));
		else {
			g = w + hf->grdhes;
			vp = hf->vp;
			vpe = vp + hf->n;
			do x += *g++ * V[*vp++].dO;
			   while(vp < vpe);
			}
		}
	else if ((o = c->o.f)) {
		hv_fwd(o, w);
		ob = c->o.b;
		v1 = (Varval*)(w + ob[2]);
		x = v1->dO;
		}
	else if ((o = c->o.e) && *o == OPRET && (i = o[1]) >= 0) {
		v1 = (Varval*)(w + i);
		x = v1->dO;
		}
	else
		x = 0.;
	if ((la = c->la)) {
		asl = (ASL_pfgh*)ew->asl;
		i = c - asl->I.cexps2_;
		x += asl->P.dv[i].scale * V[la->u.v].dO;
		}
	else if ((L = c->lp)) {
		lc = L->lc;
		lce = lc + L->n;
		for(lce = lc + L->n; lc < lce; ++lc)
			x += lc->coef * V[lc->varno].dO;
		}
	v->dO = x;
	}

/* Returns 1 if a min, max or if of the funnel has no chosen operand or
 * branch: its defined variable was never computed in this workspace. */
 static int
hfg_fwd(Ops *O, real *w)
{
	Condptrs *cp;
	Eresult *r;
	Minmaxptrs *mmp;
	int *o, *o0, *oend, **pop;
	plterm **pp;
	real *rp;
	tfinfo **ptfi, *tfi;
	void **v;

	o = O->f;
	oend = O->b;
	for(;;) {
		o0 = o;
		switch(*o) {
/*		case Hv_timesL:	*/
		case OPMULT10:
		case OPDIV10:
		case nOPPOW1i:
		case nOPPOW10:
		case nOPsignpow1i:
		case nOPsignpow10:
/*		case Hv_timesR:	*/
		case OPMULT01:
/*		case Hv_binaryR:*/
		case OPDIV01:
		case nOPPOW01:
		case nOPsignpow01:
		case nOPREM01:
		case OP_atan201:
		case OP_atan210:
/*		case Hv_binaryLR:*/
		case n_OPPOW2:
		case n_OPsignpow2:
		case OP_atan22:
		case OPDIV2:
		case nOPREM2:
/*		case Hv_plusL (x mod constant), as in hv_fwd: */
		case nOPREM10:
/*		case Hv_timesLR:*/
		case OPMULT2:
/*		case Hv_plusR:	*/
		case OPPLUS01:
/*		case Hv_plusL:	*/
		case OPPLUS10:
		case OPMINUS10:
/*		case Hv_plusLR:	*/
		case OPPLUS2:
/*		case Hv_minusR:	*/
		case OPMINUS01:
/*		case Hv_minusLR: */
		case OPMINUS2:
			r = (Eresult*)&w[o[2]];
			o += 5;
			break;
		case nOPCPOW1:
		case nOPCsignpow1:
			r = (Eresult*)&w[o[2]];
			rp = (real*)&o[4];
			o = (int*)&rp[1];
			break;

		/* less: 5 ints (6 when aligned) followed by two derpblock */
		/* pointers, as the reader builds it and hv_fwd skips it */
#ifdef X64_bit_pointers
		case OPLESS01align:
		case OPLESS10align:
		case OPLESS2align:
			r = (Eresult*)&w[o[2]];
			o += 6 + 2*sizeof(derpblock*)/sizeof(int);
			break;
#endif
		case nOPLESS01:
		case nOPLESS10:
		case nOPLESS2:
			r = (Eresult*)&w[o[2]];
			o += 5 + 2*sizeof(derpblock*)/sizeof(int);
			break;

/*		case Hv_unary:	*/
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
		case OP_2POW1:
		case OP_2signpow1:
/*		case Hv_negate:	*/
		case OPUMINUS1:
		case OPCOPY1:
		case OPCOPY1a:
			r = (Eresult*)&w[o[2]];
			o += 4;
			break;

/*		case Hv_vararg:	*/
		case OPMINLIST1:
		case OPMAXLIST1:
#ifdef X64_bit_pointers
		case OPMINLISTalign:
		case OPMAXLISTalign:
#endif
			r = (Eresult*)&w[o[2]];
			r->aO = 0.;	/* continue skips the clearing below */
			if (!(mmp = *(Minmaxptrs**)&w[o[2]+4]))
				return 1;	/* never evaluated */
			if (!(o = mmp->f))
				return 0;
			continue;	/* the chain ends at OPGOTOMM, then OPRET */

/*		case Hv_if:	*/
		case nOPIF1:
		case nOPIF11:
		case nOPIF12:
		case nOPIF13:
#ifdef X64_bit_pointers
		case OPIF1align:
		case OPIF11align:
		case OPIF12align:
		case OPIF13align:
#endif
			v = (void**)&w[o[4]];
			if (!(cp = (Condptrs*)v[1]))
				return 1;	/* never evaluated */
			/* A branch with derivatives ends with a copy */
			/* to the result, which clears it too; a branch */
			/* without them has none. */
			((Eresult*)&w[o[2]])->aO = 0.;
			o = cp->f;
			continue;

/*		case Hv_plterm:*/
#ifdef X64_bit_pointers
		case OP_PLTERM1align:
			pp = (plterm**)(o+5);
			goto more_plterm;
#endif
		case n_OPPLTERM1:
			pp = (plterm**)(o+4);
alignarg(more_plterm:)
			r = (Eresult*)(w + o[2]);
			o = (int*)&pp[1];
			break;

/*		case Hv_sumlist:	*/
		case OPSUMLIST1:
			r = (Eresult*)(w + o[2]);
			o = o + o[3] + 4;
			break;

/*		case Hv_func:	*/
#ifdef X64_bit_pointers
		case OP_FUNCALL1align:
			ptfi = (tfinfo**)(o+4);
			goto more_func;
#endif
		case OP_FUNCALL1:
			ptfi = (tfinfo**)(o+3);
alignarg(more_func:)
			tfi = *ptfi;
			r = (Eresult*)(w + o[2]);
			o = (int*)&ptfi[1] + tfi->n;
			break;

		case OP_GOTO:
		case OPGOTO2:
		case OP_NEXTBLK:
			o = *(int**)(o+1);
			continue;

		case OPGOTOF:
			o = *(int**)(o+1);
			continue;

		case OPGOTOF2:
		case OPGOTOF2n:
			if (!(o = *(int**)(o+1)))	/* as in hv_fwd: */
				return 0;	/* a null link ends the chain */
			continue;

		case OPVARREF:	/* plain-variable operand of min/max */
			o += 3;
			continue;

		case OPRET:	/* end of a defined variable ending in min/max */
			return 0;

		case OPGOTOMM:
			o += 2;
			continue;

#ifdef X64_bit_pointers
		case OP_GOTOalign:
		case OPGOTO2align:
		case OPGOTOFalign:
			o = *(int**)(o+2);
			continue;

		case OPGOTOF2align:
		case OPGOTOF2nalign:
			if (!(o = *(int**)(o+2)))	/* as in hv_fwd: */
				return 0;	/* a null link ends the chain */
			continue;

		case OP_NEXTBLKalign:
			o = *(int**)(o+2);
			continue;

		case OPCPOW1align:
		case OPCsignpow1align:
			r = (Eresult*)(w + o[2]);
			rp = (real*)&o[5];
			o = (int*)&rp[1];
			break;

		case OPGOTOBalign:	/* as in hv_fwd */
			++o;
#endif
		case OPGOTOB:
			pop = (int**)(o+1);
			o = (int*)&pop[1];
			continue;

		default:/*DEBUG*/
			fprintf(Stderr, "bad *o = %d in hfg_fwd\n", *o);
			exit(1);
			r = 0; /* not reached */
		}
		r->aO = 0.;
		if (o0 == oend)
			break;
		}
	return 0;
	}

 static void
hfg_back(Ops *O, real *w)
{
	Condptrs *cp;
	Eresult *r, *L, *R;
	Minmaxptrs *mmp;
	int k, *o, *o1, *oe, *oend;
	real t1;
	void **v;

	o = O->b;
	oend = O->f;
	r = (Eresult*)(w + o[2]);
	r->aO = 1.;
 top:
	for(;;) {
		switch(*o) {
		case OPRET:
			return;
		case OPGOTOB:
			o = *(int**)(o + 1);
			goto top;
#ifdef X64_bit_pointers
		case OPGOTOBalign:
			o = *(int**)(o + 2);
			goto top;
#endif
/*		case Hv_timesR: */
/*		case Hv_binaryR: */
		case OPDIV01:
		case nOPPOW01:
		case nOPsignpow01:
		case nOPLESS01:
		alignarg(case OPLESS01align:)
		case nOPREM01:
		case OP_atan201:
			r = (Eresult*)(w + o[2]);
			R = (Eresult*)(w + o[4]);
			R->aO += r->aO * r->dL;
			break;

		case OPMULT01:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			R->aO += r->aO * L->O;
			break;

/*		case Hv_binaryLR: */
		case n_OPPOW2:
		case n_OPsignpow2:
		case OP_atan22:
/*		case Hv_timesLR: */
		case OPDIV2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO  += r->aO*r->dL;
			R->aO  += r->aO*r->dR;
			break;

		case nOPREM2:	/* d/dx = 1, d/dy = r->dL; see hv_fwd */
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO  += r->aO;
			R->aO  += r->aO*r->dL;
			break;

		case nOPLESS2:
		alignarg(case OPLESS2align:)
			r = (Eresult*)(w + o[2]);	/* r->dR holds a derpblock* */
			L = (Eresult*)(w + o[3]);	/* nOPLESS2 uses r->dL2 instead of r->dR */
			R = (Eresult*)(w + o[4]);
			L->aO  += r->aO*r->dL;
			R->aO  += r->aO*r->dL2;
			break;

/*		case Hv_unary: */
/*		case Hv_timesL: */
		case n_OPABS1:
		case nOPLESS10:
		alignarg(case OPLESS10align:)
		case nOPCPOW1:
		alignarg(case OPCPOW1align:)
		case nOPPOW10:
		case nOPCsignpow1:
		alignarg(case OPCsignpow1align:)
		case nOPsignpow10:
		case OP_acos1:
		case OP_acosh1:
		case OP_asin1:
		case OP_asinh1:
		case OP_atan1:
		case OP_atan210:
		case OP_atanh1:
		case OP_cos1:
		case OP_cosh1:
		case OP_log101:
		case OP_log1:
		case OP_logistic1:
		case OP_sin1:
		case OP_sinh1:
		case OP_sqrt1:
		case OP_tan1:
		case OPtanh1:
		case OP_2POW1:
		case OP_2signpow1:
		case OPDIV10:
		case nOPPOW1i:
		case nOPsignpow1i:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->aO  += r->aO * r->dL;
			break;

		case OP_exp1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->aO  += r->aO * r->O;
			break;

/*		case Hv_vararg:	*/
#ifdef X64_bit_pointers
		case OPMINLISTalign:
		case OPMAXLISTalign:
#endif
		case OPMINLIST1:
		case OPMAXLIST1:
			mmp = *(Minmaxptrs**)(w + o[2] + 4);
			if ((k = mmp->d) >= 0) {
				r = (Eresult*)(w + o[2]);
				L = (Eresult*)(w + k);
				L->aO += r->aO;
				}
			o = mmp->b;
			continue;

/*		case Hv_if:	*/
#ifdef X64_bit_pointers
		case OPIF1align:
		case OPIF11align:
		case OPIF12align:
		case OPIF13align:
#endif
		case nOPIF1:
		case nOPIF11:
		case nOPIF12:
		case nOPIF13:
			v = (void**)&w[o[4]];
			cp = (Condptrs*)v[1];
			/* A branch with derivatives ends with a copy */
			/* (OPCOPY1 or OPCOPY1a) from its value to the */
			/* result of the if, which passes aO on, as in */
			/* hv_back: adding aO to cp->bder here as well */
			/* counted the branch twice. */
			o = cp->b;
			continue;

#ifdef X64_bit_pointers
		/* same operand layout as n_OPPLTERM1: only the plterm */
		/* pointer that follows is shifted for alignment */
		case OP_PLTERM1align:
#endif
		case n_OPPLTERM1:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->aO += r->dL * r->aO;
			break;

		case OPSUMLIST1:
			r = (Eresult*)(w + o[2]);
			t1 = r->aO;
			o1 = o + 4;
			oe = o1 + o[3];
			while(o1 < oe) {
				if ((k = *o1++) >= 0) {
					L = (Eresult*)(w + k);
					L->aO += t1;
					}
				}
			break;

/*		case Hv_func: */
		case OP_FUNCALL1:
			func_back1(o, w, (tfinfo**)(o+3));
			break;

#ifdef X64_bit_pointers
		case OP_FUNCALL1align:
			func_back1(o, w, (tfinfo**)(o+4));
			break;
#endif

/*		case Hv_negate: */
		case OPUMINUS1:
			L = (Eresult*)(w + o[3]);
 neg_end:
			r = (Eresult*)(w + o[2]);
			L->aO -= r->aO;
			break;

/*		case Hv_plusR: */
		case OPPLUS01:
			L = (Eresult*)(w + o[4]);
			goto plus_end;

/*		case Hv_plusL: */
		case OPPLUS10:
		case OPMINUS10:
		case nOPREM10:	/* x mod c: derivative 1 w.r.t. x */
			L = (Eresult*)(w + o[3]);
 plus_end:
			r = (Eresult*)(w + o[2]);
			L->aO += r->aO;
			break;

/*		case Hv_plusLR: */
		case OPPLUS2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO += t1 = r->aO;
			R->aO += t1;
			break;

/*		case Hv_minusR: */
		case OPMINUS01:
			L = (Eresult*)(w + o[4]);
			goto neg_end;

/*		case Hv_minusLR: */
		case OPMINUS2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO += t1 = r->aO;
			R->aO -= t1;
			break;

		case OPMULT10:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO  += r->aO * R->O;
			break;

/*		case Hv_timesLR: */
		case OPMULT2:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			R = (Eresult*)(w + o[4]);
			L->aO  += r->aO*R->O;
			R->aO  += r->aO*L->O;
			break;

		  case OPCOPY1:
		  case OPCOPY1a:
			r = (Eresult*)(w + o[2]);
			L = (Eresult*)(w + o[3]);
			L->aO += r->aO;
			break;

		  case OPVARREF:	/* the variable's cell: nothing to pass on */
			break;

		  default:/*DEBUG*/
			fprintf(Stderr, "bad *o = %d in hfg_back\n", *o);
			exit(1);
		  }
		if (o == oend)
			break;
		o -= o[1];
		}
	}

 void
funnelhes_ew_ASL(EvalWorkspace *ew)
{
	ASL_pfgh *asl;
	Eresult *u;
	Varval *V, *v;
	cexp *c;
	hes_fun *hf;
	int *e, nd, *vp, *vp1, *vpe;
	real *g, *h, *w;

	asl = (ASL_pfgh*)ew->asl;
	ew->x0kind &= ~ASL_need_funnel;
	w = ew->w;
	V = (Varval*)w;
	for(hf = asl->I.hesthread; hf; hf = hf->hfthread) {
		if (hf->og)
			continue;
		g = w  + hf->grdhes;
		nd = hf->nd;
		h = g + nd;
		c = hf->c;
		vp = hf->vp;
		vpe = vp + nd;

		do V[*vp++].aO = 0.;
		   while(vp < vpe);

		/* Funnels of all functions are recomputed, also of functions */
		/* not evaluated at this x, whose Hessians are not used.  The */
		/* operands chosen by min, max and if are set by evaluations: */
		/* skip a defined variable never computed in this workspace, */
		/* whose min, max or if have no chosen operand (null: the */
		/* reader lists these cells in wkinit0). */
		if (hfg_fwd(&c->o, w))
			continue;
		hfg_back(&c->o, w);

		vp = hf->vp;
		do {
			v = &V[*vp++];
			*g++ = v->aO;
			v->dO = v->aO = v->adO = 0;
			}
			while(vp < vpe);

		vp = hf->vp;
		vpe = vp + hf->n;
		do {
			v = &V[*vp++];
			v->dO = 1;
			if ((e = c->o.f)) {
				hv_fwd(e, w);
				hv_back(c->o.b, w, 0., 1.);
				}
			/* no derivative code: no contribution */
			v->dO = 0;
			vp1 = hf->vp;
			do {
				v = &V[*vp1++];
				*h++ = v->aO;
				v->aO = v->adO = 0;
				}
				while(vp1 < vpe);
			}
			while(vp < vpe);
		}
	}

 typedef struct
Dvsel {	/* the functions in a Hessian-vector product */
	const real *y;	/* constraint weights, or 0 */
	const real *ow;	/* weights of objectives no..noe-1; 0: weight 1 */
	int co;		/* >= 0: constraint co alone, weight 1 */
	int no, noe;
	int anyc, anyo;	/* whether some constraint, objective has a weight */
	} Dvsel;

 static void
dvsel_init(ASL_pfgh *asl, Dvsel *d, const real *y, int co, int no, int noe, const real *ow)
{
	int i;

	d->y = y;
	d->co = co;
	d->no = no;
	d->noe = noe;
	d->ow = ow;
	/* Only nonlinear functions are evaluated for a product: weights of
	   linear ones leave the shared defined variables without values. */
	d->anyc = co >= 0;
	if (y)
		for(i = 0; i < nlc && !d->anyc; ++i)
			d->anyc = y[i] != 0.;
	d->anyo = 0;
	for(i = no; i < noe && i < nlo && !d->anyo; ++i)
		d->anyo = !ow || ow[i-no] != 0.;
	}

 static int
first_range(const int *s, int n, int i)	/* k with s[k] <= i < s[k+1] */
{
	int k, lo = 0;

	while(n - lo > 1) {
		k = (lo + n) >> 1;
		if (s[k] <= i)
			lo = k;
		else
			n = k;
		}
	return lo;
	}

 static int
dv_needed(ASL_pfgh *asl, Dvsel *d, int i)
{
	/* Whether defined variable i can be used by a function in the
	   product.  The others need not have been evaluated at this x: their
	   cells (such as the operand that a min or max selects) may hold no
	   values yet, so hv_fwd and hv_back must not visit them. */
	const int *s;
	int k, nc;

	if (i >= asl->P.ncom)	/* a segment of a split defined variable */
		i = first_range(asl->P.dvsp0, asl->P.ncom, i);
	if (i < comb)
		return 1;
	if (i < comb + comc)
		return d->anyc;
	if (i < comb + comc + como)
		return d->anyo;
	nc = asl->i.n_con0;
	if ((s = c_cexp1st) && i < s[nc + n_lcon]) {
		if (i >= s[nc])
			return 0;	/* of a logical constraint */
		k = first_range(s, nc, i);
		return d->co >= 0 ? k == d->co : d->y && d->y[k] != 0.;
		}
	if ((s = o_cexp1st) && i >= s[0] && i < s[n_obj]) {
		k = first_range(s, n_obj, i);
		return k >= d->no && k < d->noe && (!d->ow || d->ow[k - d->no] != 0.);
		}
	return 1;
	}

 static char *
dv_mask(ASL_pfgh *asl, Dvsel *d)
{
	/* dv_needed for every defined variable (not segment), in one pass:
	   O(P.ncom + n_con + n_obj) instead of a binary search per variable.
	   Returns a new_mblk block for del_mblk. */
	char *m;
	const int *s;
	int i, ie, k, n, nc;

	n = asl->P.ncom;
	m = (char*)new_mblk(htcl(n));
	for(i = 0; i < n; ++i)
		m[i] = 1;
	for(i = comb, ie = comb + comc; i < ie; ++i)
		m[i] = (char)d->anyc;
	for(ie += como; i < ie; ++i)
		m[i] = (char)d->anyo;
	nc = asl->i.n_con0;
	if ((s = c_cexp1st)) {
		for(k = 0; k < nc; ++k)
			for(i = s[k], ie = s[k+1]; i < ie; ++i)
				m[i] = (char)(d->co >= 0 ? k == d->co
					: d->y && d->y[k] != 0.);
		for(i = s[nc], ie = s[nc + n_lcon]; i < ie; ++i)
			m[i] = 0;	/* of a logical constraint */
		}
	if ((s = o_cexp1st))
		for(k = 0; k < n_obj; ++k)
			for(i = s[k], ie = s[k+1]; i < ie; ++i)
				m[i] = (char)(k >= d->no && k < d->noe
					&& (!d->ow || d->ow[k - d->no] != 0.));
	return m;
	}

 static void
hvp0comp(EvalWorkspace *ew, real *hv, const real *p, int nobj, const real *ow, const real *y)
	/* p = direction */
	/* y = Lagrange multipliers */
	/* hv = result */
{
	ASL_pfgh *asl;
	Varval *v, *vp, *x, *x0, *x1, *xe;
	cexp *c, *c1;
	const real *p1;
	int *dvsp0, *e, gm, i, i0, i1, j, n, nc, ndv, *ndvsp, no, noe, nov, *ov, *ove;
	linarg *la;
	lincoef *lc, *lce;
	linpart *L;
	ps_func *f, *f0;
	psb_elem *b, *be;
	psg_elem *g, *ge;
	real *cscale, g1, g2, *oc, t, t2, *W;
	Dvsel ds;
	char *dvm;

#ifdef IGNORE_BOGUS_WARNINGS
	c = 0;
	dvsp0 = ndvsp = 0;
	x1 = 0;
#endif

	asl = (ASL_pfgh*)ew->asl;
	W = ew->w;
	if (ew->x0kind & ASL_need_funnel)
		funnelhes_ew_ASL(ew);
	if (nobj >= 0 && nobj < n_obj) {
		ow = ow ? ow + nobj : &edag_one_ASL;
		no = nobj;
		noe = no + 1;
		}
	else {
		no = noe = 0;
		if (ow)
			noe = n_obj;
		}
	dvsel_init(asl, &ds, y, -1, no, noe, ow);
	dvm = asl->P.ncom ? dv_mask(asl, &ds) : 0;
	x0 = (Varval*)W;
	vp = x0 + asl->i.defvar0;
	n = c_vars >= o_vars ? c_vars : o_vars;
	/* suf_sos lowers n_var, not c_vars and o_vars (n_var when read): */
	/* p and hv have n_var elements.  The variables it removes are */
	/* linear and come after the nonlinear ones. */
	if (n > n_var)
		n = n_var;
	for(la = asl->P.lalist; la; la = la->lnext) {
		ov = la->ov;
		ove = ov + la->nnz;
		oc = la->oc;
		t = p[*ov]**oc++;
		while(++ov < ove)
			t += p[*ov]**oc++;
		x = x0 + la->u.v;
		x->dO = t;
		x->aO = x->adO = 0;
		}
	p1 = p;
	x = x0;
	for(xe = x + n; x < xe; x++) {
		x->dO = *p1++;
		x->aO = x->adO = 0.;
		}
	if ((ndv = asl->P.ncom)) {
		dvsp0 = asl->P.dvsp0;
		ndvsp = asl->P.ndvsp;
		x1 = (Varval*)ew->dv;
		c = cexps;
		for(i = 0; i < ndv; ++i) {
			if (!dvm[i])
				continue;
			if ((i1 = ndvsp[i])) {
				i1 += i0 = dvsp0[i];
				do hv_fwd0(ew, c + i0, &vp[i0]);
				   while(++i0 < i1);
				}
			hv_fwd0(ew, c + i, x1 + i);
			}
		}
	if (!y || (nc = n_con) <= 0)
		goto no_y;
	cscale = asl->i.lscale;
	f0 = asl->P.cps;
	for(i = 0; i < nc; ++i) {
	    if ((t2 = y[i])) {
		if (cscale)
			t2 *= cscale[i];
		f = f0 + i;
		for(b = f->pi.b, be = f->pi.be; b < be; b++)
			hv_elem(b, W, t2);
		for(g = f->g, ge = f->ge; g < ge; g++) {
			gm = g->gm;
			g1 = W[gm+1];
			for(b = g->pi.b, be = g->pi.be; b < be; b++)
				hv_elem(b, W, t2*g1);
			if ((g2 = W[gm+2])) {
				oc = W + gm + 3;
				ov = g->ov;
				nov = g->nov;
				t = 0.;
				for(j = 0; j < nov; ++j)
					t += oc[j]*p[ov[j]];
				t *= t2*g2;
				for(j = 0; j < nov; ++j)
					x0[ov[j]].aO += t*oc[j];
				}
			}
		}
	    }
 no_y:
	for(; no < noe; no++) {
	    if ((t2 = *ow++)) {
		f = asl->P.ops + no;
		for(b = f->pi.b, be = f->pi.be; b < be; b++)
			hv_elem(b, W, t2);
		for(g = f->g, ge = f->ge; g < ge; g++) {
			gm = g->gm;
			g1 = W[gm+1];
			for(b = g->pi.b, be = g->pi.be; b < be; b++)
				hv_elem(b, W, t2*g1);
			if ((g2 = W[gm+2])) {
				t = 0.;
				oc = W + gm + 3;
				ov = g->ov;
				nov = g->nov;
				for(j = 0; j < nov; ++j)
					t += oc[j]*p[ov[j]];
				t *= t2*g2;
				for(j = 0; j < nov; ++j)
					x0[ov[j]].aO += t*oc[j];
				}
			}
		}
	    }
	for(i = ndv; --i >= 0; ) {
		if (!dvm[i])
			continue;
		x = x1 + i;
		c1 = c + i;
		if ((t = x->aO) && (L = c1->lp))
			for(lc = L->lc, lce = lc + L->n; lc < lce; ++lc)
				x0[lc->varno].aO += t * lc->coef;
		if (c1->hfun)
			funnel_back(ew, c1, x, t);
		else if ((e = c1->o.b))
			hv_back(e, W, t, x->adO);
		/* no derivative code: no contribution */
		/* The segments of a split defined variable come after the
		 * variable itself: its backward pass sets their adjoints. */
		if ((i1 = ndvsp[i])) {
			i1 += i0 = dvsp0[i];
			do {
				v = &vp[--i1];
				c1 = c + i1;
				if ((t = v->aO) && (L = c1->lp))
					for(lc = L->lc, lce = lc + L->n; lc < lce; ++lc)
						x0[lc->varno].aO += t * lc->coef;
				if (c1->hfun)
					funnel_back(ew, c1, v, t);
				else if ((e = c1->o.b))
					hv_back(e, W, t, v->adO);
				/* no derivative code: no contribution */
				} while(i1 > i0);
			}
		}
	for(la = asl->P.lalist; la; la = la->lnext) {
		if ((t = x0[la->u.v].aO)) {
			ov = la->ov;
			ove = ov + la->nnz;
			oc = la->oc;
			do x0[*ov++].aO += t**oc++;
				while(ov < ove);
			}
		}
	x = x0;
	while(x < xe)
		*hv++ = (x++)->aO;
	/* variables mpec_adjust (ASL_cc_simplify) added after c_vars */
	/* and o_vars are linear slacks: their components are 0 */
	if (n < n_var)
		memset(hv, 0, (n_var - n)*sizeof(real));
	if (dvm)
		del_mblk(dvm);
	}

 static real *	/* Compute vector x0 = mat(h)*y0,	*/
		/* where h = upper triang of mat(h).	*/
dtmul(int n, real *x0, real *h, real *y0)
{
	int i;
	real *hi, t, *x, *y, *y1, yi;

	y1 = y0;
	--h;
	for(i = 0; i < n; i++) {
		hi = ++h + i;
		yi = *y1++;
		t = yi**hi;
		x = x0;
		y = y0;
		while(h < hi) {
			t += *y++**h;
			*x++ += yi**h++;
			}
		*x = t;
		}
	return x0;
	}
/* hv += the product of range r's stored Hessian (W + r->hest) with */
/* direction p; w: scratch of 2*min(r->n, r->nv). */
 static void
hv_range(range *r, const real *p, real *W, real *hv, real *w)
{
	int n, nv, *ov, *ove, *ui, *uie;
	linarg *la, **lap, **lape;
	real *oc, t, *wi;

	n = r->n;
	nv = r->nv;
	wi = w;
	if (n < nv) {
		lap = r->lap;
		lape = lap + n;
		do {
			la = *lap++;
			ov = la->ov;
			ove = ov + la->nnz;
			oc = la->oc;
			t = p[*ov]**oc++;
			while(++ov < ove)
				t += p[*ov]**oc++;
			*wi++ = t;
			}
			while(lap < lape);
		wi = dtmul(n, w + n, W + r->hest, w);
		lap = r->lap;
		do if ((t = *wi++)) {
			la = *lap;
			ov = la->ov;
			ove = ov + la->nnz;
			oc = la->oc;
			do hv[*ov++] += t**oc++;
				while(ov < ove);
			}
			while(++lap < lape);
		}
	else {
		ui = r->ui;
		uie = ui + nv;
		do *wi++ = p[*ui++];
			while(ui < uie);
		wi = dtmul(nv, w + nv, W + r->hest, w);
		ui = r->ui;
		do hv[*ui++] += *wi++;
			while(ui < uie);
		}
	}

/* hv += the rank-one terms of the groups of constraints i0, ..., i1-1 */
/* (y: the multipliers, cscale: constraint scaling or 0). */
 static void
hv_congroups(ASL_pfgh *asl, const real *W, const real *p, const real *y,
	const real *cscale, int i0, int i1, real *hv)
{
	int i, j, nov, *ov;
	ps_func *ps;
	psg_elem *g, *ge;
	const real *oc;
	real t, t1, t2;

	for(i = i0; i < i1; ++i)
	    if ((t = cscale ? cscale[i] * y[i] : y[i]))
		for(ps = asl->P.cps + i, g = ps->g, ge = ps->ge; g < ge; g++)
		    if ((t2 = W[g->gm+2]) && (nov = g->nov) > 0) {
			ov = g->ov;
			oc = W + g->gm + 3;
			t1 = p[*ov] * oc[0];
			for(j = 1; j < nov; ++j)
				t1 += p[ov[j]] * oc[j];
			t2 *= t*t1;
			for(j = 0; j < nov; ++j)
				hv[ov[j]]  += t2 * oc[j];
			}
	}

#ifdef MULTIPLE_THREADS
/* Estimated work of range r in a product (hv_range), in multiply-adds: */
/* d*d for the stored triangle (dtmul: two per entry off the diagonal), */
/* 2 per coefficient for forming and scattering the range's direction, */
/* and HV_RANGE_COST for the fixed cost of a range (loop set-up, the */
/* scratch, cache misses on the range's data).  Without the last term */
/* the slices of models with many ranges of dimension 1-2 differed by */
/* 30 % in time. */
#ifndef HV_RANGE_COST
#define HV_RANGE_COST 10.
#endif
 static real
hv_rwork(range *r)
{
	linarg **lap, **lape;
	real t;
	int d;

	if (r->n < r->nv) {
		d = r->n;
		for(t = 0., lap = r->lap, lape = lap + d; lap < lape; ++lap)
			t += 2*(*lap)->nnz;
		}
	else {
		d = r->nv;
		t = 2*d;
		}
	return t + (real)d*d + HV_RANGE_COST;
	}

/* Estimated work of the groups of constraint i (hv_congroups), in */
/* the units of hv_rwork: 2 per variable of a group, 1 per group. */
 static real
hv_cwork(ASL_pfgh *asl, int i)
{
	ps_func *ps = asl->P.cps + i;
	psg_elem *g;
	real t = 0.;

	for(g = ps->g; g < ps->ge; ++g)
		t += 2*g->nov + 1;
	return t;
	}

/* Record n_var and n_con in tp and the work of the constraint groups */
/* for them; slices computed for other sizes are recomputed. */
 static void
hv_sizes(ASL_pfgh *asl, ParHvInfo *tp)
{
	int i;

	tp->nvar = n_var;
	tp->ncon = n_con;
	tp->cwork = 0.;
	if (asl->P.ncongroups)
		for(i = 0; i < n_con; ++i)
			tp->cwork += hv_cwork(asl, i);
	if (tp->th)
		tp->th->m = 0;
	}

/* The per-model part of ew's ParHvInfo: the array of ranges, */
/* in the serial order, and the work estimates. */
 static ParHvInfo*
hv_info(ASL_pfgh *asl, EvalWorkspace *ew)
{
	Ihinfo *ihi;
	ParHvInfo *tp;
	range *r, **rv;
	int d;

	tp = (ParHvInfo*)M1zapalloc(sizeof(ParHvInfo)
			+ asl->P.nran*sizeof(range*));
	tp->asl = asl;
	tp->rv = rv = (range**)(tp + 1);
	for(ihi = asl->P.ihi1; ihi && (r = ihi->r); ihi = ihi->next)
		for(; r; r = r->rlist.prev) {
			*rv++ = r;
			tp->rwork += hv_rwork(r);
			if ((d = r->n < r->nv ? r->n : r->nv) > tp->dmax)
				tp->dmax = d;
			}
	tp->nr = (int)(rv - tp->rv);
	hv_sizes(asl, tp);
	return ew->parhvinfo = tp;
	}

/* Split items 0, ..., n-1 of total work W into m contiguous slices of */
/* about W/m each: slice t is cut[t], ..., cut[t+1]-1.  Ranges when */
/* asl == 0, else constraints. */
 static void
hv_cuts(ParHvInfo *tp, ASL_pfgh *asl, int n, real W, int m, int *cut)
{
	int i, t;
	real s;

	cut[0] = 0;
	for(i = 0, t = 1, s = 0.; i < n && t < m; ) {
		s += asl ? hv_cwork(asl, i) : hv_rwork(tp->rv[i]);
		++i;
		while(t < m && s >= t*(W/m))
			cut[t++] = i;
		}
	while(t <= m)
		cut[t++] = n;
	}

/* Reals per padding unit, a power of two: 128 bytes, two lines of */
/* 64 bytes, since Intel processors prefetch lines in pairs and some */
/* ARM64 processors have 128-byte lines (as crossbeam's CachePadded). */
/* It costs at most 15 reals per vector. */
#ifndef HV_LINE
#define HV_LINE 16
#endif
#define HV_ROUND(n) (((n) + (size_t)HV_LINE - 1) & ~((size_t)HV_LINE - 1))

/* The per-thread arrays for m threads, and the slices for m. */
 static ParHvThr*
hv_threads(ParHvInfo *tp, int m)
{
	ASL_pfgh *asl = tp->asl;
	ParHvThr *th;
	char *a;
	real *s;
	size_t L, Lp, nvs, ds;
	int t;

	if (!(th = tp->th) || th->mmax < m || th->nvmax < n_var) {
		/* A smaller block from an earlier call is left to */
		/* ASL_free: M1alloc recorded it (#70).  Layout: the */
		/* header, pointers and ints, then the reals from a */
		/* cache-line boundary, each hvt[t] and scr[t] rounded */
		/* up to whole lines (stride nvs and ds). */
		nvs = HV_ROUND((size_t)n_var);
		ds = HV_ROUND(2*(size_t)tp->dmax);
		Lp = sizeof(ParHvThr) + 2*m*sizeof(real*) + m*sizeof(Thparshv1)
			PTHREADS(+ m*sizeof(pthread_t))
			+ 2*(m+1)*sizeof(int);
		L = Lp + ((m-1)*nvs + m*ds + HV_LINE)*sizeof(real);
		th = (ParHvThr*)M1zapalloc(L);
		th->hvt = (real**)(th + 1);
		th->scr = th->hvt + m;
		th->tpv1 = (Thparshv1*)(th->scr + m);
		th->rcut = (int*)(th->tpv1 + m);
		PTHREADS(th->T = (pthread_t*)th->rcut;)
		PTHREADS(th->rcut = (int*)(th->T + m);)
		th->ccut = th->rcut + m + 1;
		a = (char*)th + Lp;
		s = (real*)(a + ((HV_LINE*sizeof(real)
			- (size_t)a % (HV_LINE*sizeof(real)))
			% (HV_LINE*sizeof(real))));
		for(t = 0; t < m; ++t) {
			th->hvt[t] = t ? s + (t-1)*nvs : 0;
			th->scr[t] = s + (m-1)*nvs + t*ds;
			th->tpv1[t].tp = tp;
			th->tpv1[t].tno = t;
			}
		th->mmax = m;
		th->nvmax = n_var;
		tp->th = th;
		}
	if (th->m != m) {
		hv_cuts(tp, 0, tp->nr, tp->rwork, m, th->rcut);
		hv_cuts(tp, asl, n_con, tp->cwork, m, th->ccut);
		th->m = m;
		}
	return th;
	}

/* Slice t of the product: its ranges and constraint groups, into hv */
/* (t = 0) or into the private hvt[t]. */
 static void
hv_slice(ParHvInfo *tp, int t)
{
	ParHvThr *th = tp->th;
	real *h, *w;
	int i, ie;

	h = t ? th->hvt[t] : tp->hv;
	w = th->scr[t];
	for(i = th->rcut[t], ie = th->rcut[t+1]; i < ie; ++i)
		hv_range(tp->rv[i], tp->p, tp->W, h, w);
	if (tp->y)
		hv_congroups(tp->asl, tp->W, tp->p, tp->y, tp->asl->i.lscale,
			th->ccut[t], th->ccut[t+1], h);
	}

/* hv[j] += hvt[1][j] + ... + hvt[m-1][j] for j0 <= j < j1, in this */
/* order, leaving those hvt[t][j] zero for the next product. */
 static void
hv_reduce(ParHvInfo *tp, int j0, int j1)
{
	ParHvThr *th = tp->th;
	real *hv = tp->hv, t, *v;
	int j, k, m = th->m;

	for(j = j0; j < j1; ++j) {
		t = hv[j];
		for(k = 1; k < m; ++k) {
			v = th->hvt[k] + j;
			t += *v;
			*v = 0.;
			}
		hv[j] = t;
		}
	}

#ifndef ALLOW_OPENMP
 static void*
tstart3(void *arg)
{
	Thparshv1 *tp1 = (Thparshv1*)arg;

	hv_slice(tp1->tp, tp1->tno);
	return 0;
	}
#endif

/* The threaded part of a product: the ranges and, with y != 0, the */
/* constraint groups, with m threads.  Returns the number used. */
 static int
hv_par(ParHvInfo *tp, int m, real *hv, const real *p, const real *y, real *W)
{
	ASL_pfgh *asl = tp->asl;
	ParHvThr *th;
	int nused;

	th = hv_threads(tp, m);
	tp->hv = hv;
	tp->p = p;
	tp->y = y;
	tp->W = W;
#ifdef ALLOW_OPENMP
	(void)th;	/* the slices find their arrays through tp->th */
	nused = m;
#pragma omp parallel num_threads(m)
 {
	int it, k, nt;

	it = omp_get_thread_num();
	/* OpenMP may give fewer threads than asked for: then some */
	/* take more than one slice; each slice is still done once */
	/* and into its own vector, so the result is the same. */
	nt = omp_get_num_threads();
	if (it == 0)
		nused = nt;
	for(k = it; k < m; k += nt)
		hv_slice(tp, k);
#pragma omp barrier
	hv_reduce(tp, (int)((size_t)n_var*it/nt), (int)((size_t)n_var*(it+1)/nt));
 }
#else
	{
	int it, j;
	void *rc;

	for(it = 1; it < m; ++it)
		if ((j = pthread_create(&th->T[it], 0, &tstart3, th->tpv1 + it))) {
			fprintf(Stderr, "hvpcomp_ew_ASL:  return %d from pthread_create.\n", j);
			break;
			}
	nused = it;
	for(j = it; j < m; ++j)	/* slices of threads not started */
		hv_slice(tp, j);
	hv_slice(tp, 0);
	while(it > 1)
		if ((j = pthread_join(th->T[--it], &rc)))
			fprintf(Stderr, "Return %d from pthread_join for thread %d\n", j, it);
	/* pthreads: no barrier here, so the reduction is serial */
	hv_reduce(tp, 0, n_var);
	}
#endif
	return nused;
	}
#endif /* MULTIPLE_THREADS */

#ifdef MULTIPLE_THREADS
 EvalWorkspace*
ewalloc4_ASL(ASL_pfgh *asl, EvalWorkspace *ew)
{
	/* Similar to ewalloc2_ASL, but omitting H0. */

	EvalWorkspace *rv;
	Varval *v, *ve;
	arglist *al;
	char *s;
	const char **sa;
	func_info *fi;
	int i, nc, nf, nlogc, nlv, no, nv, nv0, nvx;
	real *d, *lastx, *ra, *w;
	size_t extra, L, La, Le, Lo, Lu, Lx, Lxc, *nxc;
	tfinfo **ptfi, *tfi;
#ifdef NANDEBUG
	typedef union {real r; unsigned int x[2]; } U;
	U u0, *u, *ue;
#endif

	switch (asl->i.ASLtype) {
	  /* case ASL_read_fgh: */
	  /* case ASL_read_pfg: */
	  case ASL_read_pfgh:
		break;
	  default:
		fprintf(Stderr, "\nUnexpected ASLtype = %d in ewalloc4(()\n", asl->i.ASLtype);
		fflush(Stderr);
		exit(1);
		}
	nc = nclcon;
	nlogc = n_lcon;
	no = n_obj;
	nf = asl->i.nfinv;
	nv = asl->i.n_var_;
	La = nf * sizeof(arglist);
	Lo = (nc + no)*sizeof(real);
	Lu = asl->I.gscrx * sizeof(real);
	/* Lastx: room for all variables, as in ewalloc2_ASL */
	Lx = (asl->i.n_var0 + asl->i.nsufext[ASL_Sufkind_var])*sizeof(real);
	if (Lx < x0len)
		Lx = x0len;
	Le = (sizeof(EvalWorkspace) + sizeof(real) - 1) & ~(sizeof(real)-1);
	Lxc = ((2*(nc + no)+ nlogc)*sizeof(size_t) + sizeof(real) - 1) & ~(sizeof(real)-1);
	nlv = nlvhes_ASL((ASL*)asl);
	L = La + Le + Lo + Lu + Lx + asl->i.derplen
		+ asl->i.wlen + asl->i.numlen + Lxc
		+ asl->i.ra_max*sizeof(real) + asl->i.sa_max*sizeof(char*);
	if (L & (sizeof(real) - 1)) {
		extra = sizeof(real) - (L & (sizeof(real) - 1));
		L += extra;
		}
	rv = (EvalWorkspace*) M1alloc(L);
	ACQUIRE_MBLK_LOCK(&asl->i, MemLock);
	++asl->i.n_ew0;
	*asl->i.pewthread = rv;
	asl->i.pewthread = &rv->ewthread;
	FREE_MBLK_LOCK(&asl->i, MemLock);
	s = (char*)rv + Le;
	memset(rv, 0, Le + Lxc);
	rv->asl = (ASL*)asl;
	rv->nlv = nlv;
	rv->nxval = 1;
	rv->x0kind = ASL_first_x;
	nxc = (size_t*)s;
	rv->ncxval = nxc;
	rv->ncxgval = nxc += nc;
	rv->nlxval = nxc += nc;
	rv->noxval = nxc += nlogc;
	rv->noxgval = nxc += no;
	s += Lxc;
	rv->hop_free = rv->hop_free0 = 0;
	rv->uhw_free = rv->uhw_free0 = rv->uhw_free_end = 0;
	rv->H0 = 0;
	lastx = (real*)s;
	memset(lastx, 0, Lx);
	s += Lx;
	rv->unopscr = (real*)s;
	s += Lu;
	rv->oyow0 = (real*)s;
	s += Lo;
	memcpy(s, asl->i.numvals, asl->i.numlen);
	rv->w = w = (real*)(s += asl->i.numlen);
#ifdef NANDEBUG
	u0.x[0] = 0x12345678;
	u0.x[1] = 0xfff7abcd;	/* signalling NaN */
	u = (U*)w;
	ue = (U*)(w + asl->P.rtodo);
	while(u < ue)
		*u++ = u0;
	__fpu_control = _FPU_IEEE - _FPU_EXTENDED + _FPU_DOUBLE - _FPU_MASK_IM;
	_FPU_SETCW(__fpu_control);
	signal(SIGFPE, fpecatch_ASL);
#endif

	/* The following loop only matters under obscure conditions when setting */
	/* up Hessian compuations involving defined variables having linear parts */
	/* and used linearly in a constraint or objective. */
	/* With default AMPL settings, this situation does not arise. */
	v = (Varval*)w;
	for(ve = v + nv; v < ve; ++v)
		v->dO = v->aO = 0.;

	memset(w + asl->P.rtodo, 0, asl->P.zaplen);
	rv->Lastx = lastx;
	nv0 = asl->i.n_var0;
	nvx = nv0 + asl->i.nsufext[ASL_Sufkind_var];
	rv->dv = (Varval*)w + nvx;
	rv->dv1 = (Varval*)rv->dv + combc + como;
	s += asl->i.wlen;
	rv->derps = d = (real*)s;
	if ((i = asl->i.maxvar - asl->i.defvar0) > 0)
		memset(d + asl->i.defvar0, 0, i*sizeof(real));
	s += asl->i.derplen;
/*	rv->derpzap = d + nvx + combc + como + comc1 + como1; */
	rv->wantderiv = want_derivs;
	rv->ndhmax = asl->P.ndhmax;
	if (asl->i.X0_) {
		memcpy(w, asl->i.X0_, nv0*sizeof(real));
		if (nv > nv0)
			memset(w + nv0, 0, (nv-nv0)*sizeof(real));
		}
	else
		memset(w, 0, nv*sizeof(real));
	if (nf) {
		ra = (real*)s;
		sa = (const char**)(ra + asl->i.ra_max);
		rv->al = al = (arglist*)(sa + asl->i.sa_max);
		ptfi = (tfinfo**)asl->i.invd;
		memset(al, 0, nf*sizeof(arglist));
		for(i = 0; i < nf; ++i, ++al) {
			tfi = ptfi[i];
			al->n = al->nin = tfi->n;
			if ((al->nr = tfi->nr))
				al->ra = ra;
			al->at = tfi->at;
			al->dig = tfi->wd;
			if ((al->nsin = tfi->n - tfi->nr))
				al->sa = sa;
			fi = tfi->fi;
			al->f = (function*)fi;
			al->funcinfo = fi->funcinfo;
			al->AE = asl->i.ae;
			}
		}
	if (asl->P.wkinit0)
		wk_init_ASL(w, asl->P.wkinit0, 0.);
	if (asl->P.wkinit2)
		wk_init_ASL(w, asl->P.wkinit2, 2.);
	if (asl->P.wkinitm1)
		wk_init_ASL(w, asl->P.wkinitm1, -1.);
	/*if (ew)*/
		memcpy(rv->w, ew->w, asl->i.wlen);
	return rv;
	}

#endif /* MULTIPLE_THREADS */

 extern void hvpinit_nc_ASL(EvalWorkspace*, int, int, const real*, const real*);

#ifdef MULTIPLE_THREADS
/* Whether threads cannot compute this product: they use the */
/* stored range Hessians alone (hv_range), so the product */
/* is computed serially when a group of ranges has none (dimension */
/* above ihd_limit: the last group of the ihi list) or when its stored */
/* Hessians are not current at this x and weights (ihd > ihdcur; x and */
/* weight changes reset ihdcur to 0, hvinit sets it). */
 static int
hv_stale(ASL_pfgh *asl, EvalWorkspace *ew)
{
	Ihinfo *ihi;

	for(ihi = asl->P.ihi1; ihi && ihi->r; ihi = ihi->next)
		if (!ihi->r->hest || ihi->ihd > ew->ihdcur)
			return 1;
	return 0;
	}

/* Estimated work (hv_rwork units) below which a product stays serial, */
/* besides 2 units per variable for adding up the threads' results. */
/* Starting and joining the threads costs 2-5 microseconds when idle */
/* OpenMP threads still spin (they do for a while by default), but */
/* 15-50 with OMP_WAIT_POLICY=PASSIVE, when they sleep; a unit takes */
/* 0.4-2 ns serial, depending on the model.  Measured with 4 threads */
/* (i7-1360P): threads pay from about 10000 units with spinning */
/* threads, and with sleeping ones from 54000-72000 on models of small */
/* ranges and above 93000 on models of large ones.  At 40000 either */
/* policy loses at most about 15-17 microseconds per product near the */
/* threshold (spinning: serial up to 3.3 times slower; sleeping: */
/* threads up to 1.9 times slower). */
#ifndef HV_THREAD_WORK
#define HV_THREAD_WORK 40000.
#endif

/* Number of threads for this product, 0 for a serial one; */
/* with threads, *ptp = ew's ParHvInfo (made here on first use). */
 static int
hv_nthreads(ASL_pfgh *asl, EvalWorkspace *ew, const real *y, ParHvInfo **ptp)
{
	ParHvInfo *tp;
	real work;
	int m;

	/* at most one thread per range; none for fewer than two ranges */
	/* or hesvecth < 2 (nran is a size_t: compare only m > 1, or a */
	/* negative hesvecth would become one thread per range) */
	if ((m = ASL_helper_threads(asl->P.hesvecth)) > 1
	 && (size_t)m > asl->P.nran)
		m = (int)asl->P.nran;
	/* Serial also with sph_opts & 128 (no threaded Hessian-vector */
	/* products) and when hv_stale says the threads cannot do it. */
	if (m < 2 || (asl->P.sph_opts & 128) || hv_stale(asl, ew))
		return 0;
	if (!(tp = ew->parhvinfo))
		tp = hv_info(asl, ew);
	else if (tp->nvar != n_var || tp->ncon != n_con)
		hv_sizes(asl, tp);	/* e.g. after suf_sos */
	/* sph_opts & 512: threads also below the threshold (for tests) */
	work = tp->rwork + (y ? tp->cwork : 0.);
	if (!(asl->P.sph_opts & 512) && work < HV_THREAD_WORK + 2.*n_var)
		return 0;
	*ptp = tp;
	return m;
	}
#endif

 void
hvpcomp_ew_ASL(EvalWorkspace *ew, real *hv, const real *p, int nobj, const real *ow, const real *y)
	/* p = direction */
	/* y = Lagrange multipliers */
	/* hv = result */
{
	ASL *a;
	ASL_pfgh *asl;
	Ihinfo *ihi;
	Varval *V, *v;
	const real *owi;
	int j, kp, kw, n, no, noe, nov, ns, nv, *ov, *ove;
	linarg *la, *lal, **lap, **lape;
	ps_func *ps;
	psg_elem *g, *ge;
	range *r;
	real *W, *oc, t, t1, t2, *p0, *s, *w, *wi;
	int cgdone = 0;	/* constraint groups done with the ranges */
#ifdef MULTIPLE_THREADS
	ParHvInfo *tp;
	int m, maxit = 1;
#endif

	a = ew->asl;
	W = ew->w;
	V = (Varval*)W;
	ASL_CHECK(a, ASL_read_pfgh, "hvpcomp");
	deriv2_errchkw_ASL(ew, 3, nobj, ow, y);
	++ew->stats.hesvec;
	asl = (ASL_pfgh*)a;
	xpsg_check_ASL(ew, nobj, ow, y);
	/* again: sphsetup or this call may have evaluated the functions */
	/* (sphsetup clears the errors recorded before) */
	deriv2_errchkw_ASL(ew, 3, nobj, ow, y);
	/* with a fixed-variable mask, zero the direction's fixed components */
	if (fixed_on(ew))
		p = fixed_direction_ASL(ew, p);
	nv = n_var;
	kp = htcl(nv*sizeof(real));
	p0 = 0;
	if ((s = asl->i.vscale)) {
		p0 = (real*)new_mblk(kp);
		for(n = 0; n < nv; n++)
			p0[n] = s[n] * p[n];
		p = p0;
		}
	if (!ew->ihdcur) {
		if (ew->ndhmax <= 0) {
			hvp0comp(ew,hv,p,nobj,ow,y);
			goto done;
			}
		if (!(n = ew->nhvprod))
			n = asl->P.ihdmin;
		if (n >= asl->P.ihdmin)
			hvpinit_nc_ASL(ew, ihd_limit, nobj, ow, y);
		}
	ew->nhvprod++;
	memset(hv, 0, nv*sizeof(real));
	/* Two passes over the linear arguments (lal) belong to the serial */
	/* loop: their directions dO here, and after the groups their */
	/* adjoints aO added into the variables' aO cells of the workspace */
	/* (not into hv: the loop adds each range's terms to hv itself). */
	/* The threads form each range's directions from p (hv_range), and */
	/* the objective and constraint groups read only W and p, so a */
	/* threaded product makes neither pass.  Both are skipped together: */
	/* the second alone would add aO values left by an earlier serial */
	/* product. */
	lal = asl->P.lalist;
#ifdef MULTIPLE_THREADS
	if ((m = hv_nthreads(asl, ew, y, &tp))) {
		/* the constraint groups in the same threads as the ranges */
		cgdone = y && asl->P.ncongroups;
		maxit = hv_par(tp, m, hv, p, cgdone ? y : 0, W);
		lal = 0;
		goto pdone;
		}
#endif
	for(la = lal; la; la = la->lnext) {
		ov = la->ov;
		ove = ov + la->nnz;
		oc = la->oc;
		t = p[*ov]**oc++;
		while(++ov < ove)
			t += p[*ov]**oc++;
		v = &V[la->u.v];
		v->dO = t;
		v->aO = v->adO = 0;
		}
	s = &W[asl->P.dOscratch];
	kw = kp + 1;
	w = (real*)new_mblk(kw);
	ns = 0;
	for(ihi = asl->P.ihi1; ihi && (r = ihi->r); ihi = ihi->next) {
		/* r->hest is a fixed offset here: the stored Hessian piece is current */
		/* only if hvpinit_nc_ASL has filled it at this x (ihd <= ihdcur). */
		if (r->hest && ihi->ihd <= ew->ihdcur)
		    for(; r; r = r->rlist.prev)
			hv_range(r, p, W, hv, w);
		else
		    for(; r; r = r->rlist.prev) {
			n = r->n;
			if (ns < n)
				ns = n;
			wi = s;
			lap = r->lap;
			lape = lap + n;
			do {
				la = *lap++;
				ov = la->ov;
				ove = ov + la->nnz;
				oc = la->oc;
				t = p[*ov]**oc++;
				while(++ov < ove)
					t += p[*ov]**oc++;
				*wi++ = t;
				}
				while(lap < lape);
			pshv_prod_ASL(ew, r, nobj, ow, y);
			lap = r->lap;
			do {
				la = *lap++;
				if ((t = V[la->u.v].aO)) {
					ov = la->ov;
					ove = ov + la->nnz;
					oc = la->oc;
					do hv[*ov++] += t**oc++;
						while(ov < ove);
					}
				}
				while(lap < lape);
			}
		}
	del_mblk(w);
	wi = s + ns;
	while(wi > s)
		*--wi = 0.;
#ifdef MULTIPLE_THREADS
 pdone:
#endif
	/* Objective groups stay serial, also after threads, and are not */
	/* in the work estimate.  Usually there are few, but a least- */
	/* squares objective has one per residual. */
	if (asl->P.nobjgroups) {
	    if (nobj >= 0 && nobj < n_obj) {
		owi = ow ? ow + nobj : &edag_one_ASL;
		no = nobj;
		noe = no + 1;
		}
	    else {
		nobj = -1;
		no = noe = 0;
		if ((owi = ow))
			noe = n_obj;
		}
	    for(; no < noe; no++)
		if ((t = *owi++)) {
		    ps = asl->P.ops + no;
		    g = ps->g;
		    for(ge = ps->ge; g < ge; g++)
			if ((t2 = W[g->gm+2]) && (nov = g->nov) > 0) {
				oc = W + g->gm + 3;
				ov = g->ov;
				t1 = p[*ov] * oc[0];
				for(j = 1; j < nov; ++j)
					t1 += p[ov[j]] * oc[j];
				t2 *= t*t1;
				for(j = 0; j < nov; ++j)
					hv[ov[j]]  += t2 * oc[j];
				}
		}
	    }
	if (asl->P.ncongroups && y && !cgdone)
		hv_congroups(asl, W, p, y, a->i.lscale, 0, n_con, hv);
	for(la = lal; la; la = la->lnext)
		if ((t = V[la->u.v].aO)) {
			ov = la->ov;
			ove = ov + la->nnz;
			oc = la->oc;
			do V[*ov++].aO += t**oc++;
				while(ov < ove);
			}
 done:
	if (p0) {
		del_mblk(p0);
		s = asl->i.vscale;
		w = hv + n_var;
		while(hv < w)
			*hv++ *= *s++;
		hv = w - n_var;	/* the projection below needs the start */
		}
#ifdef MULTIPLE_THREADS
	if (asl->P.hesvecth > 0 && (asl->P.sph_opts & 64) && asl->P.thusedhv != maxit) {
		printf("threads for Hv products = %d\n", maxit);
		fflush(stdout);
		}
	asl->P.thusedhv = maxit;
#endif
	if (fixed_zero(ew))
		fixed_vector_ASL(ew, hv);
	}

/* Variant of hvpcomp_ew_ASL that has a final nerror argument, working
   similarly to the final nerror argument to objval_(), etc. */

 void
hvpcompe_ew_ASL(EvalWorkspace *ew, real *hv, const real *p, int nobj, const real *ow, const real *y, fint *nerror)
{
	Jmp_buf **Jp, *Jsave, b;
	int xk;

	if (!nerror) {	/* as without nerror: an error ends the run */
		hvpcomp_ew_ASL(ew, hv, p, nobj, ow, y);
		return;
		}
	Jp = !nerror || *nerror >= 0 ? &ew->err_jmpw : &ew->err_jmpw1;
	Jsave = *Jp;
	*Jp = &b;
	*nerror = 0;
	xk = ew->x0kind & ASL_x_known;	/* the caller's x-known state */
	if (setjmp(b.jb)) {
		*nerror = 1;
		if (!xk)	/* x not left known by the interrupted call */
			ew->x0kind &= ~ASL_x_known;
		}
	else
		hvpcomp_ew_ASL(ew, hv, p, nobj, ow, y);
	*Jp = Jsave;
	}

#ifdef DMG_DEBUG
 static void
dbprint1(ASL_pfgh *asl, range *r, real *s, pthread_t tno)
{
	int i, n, *ov, *ove;
	linarg *la, **lap, **lape;
	real *oc, t;

	printf("pshv_prod th %ld {\n", tno);
	printf("range %lx = %d x %d:", r, r->n, r->nv);
	lap = r->lap;
	lape = lap + (n = r->n);
	while(lap < lape) {
		la = *lap++;
		ov = la->ov;
		oc = la->oc;
		t = *oc++;
		if (t < 0.) {
			t = -t;
			printf("\n\t-");
			}
		else
			printf("\n\t");
		if (t != 1.)
			printf("%g*", t);
		ove = ov + la->nnz;
		printf("x%d", *ov++);
		while(ov < ove) {
			t = *oc++;
			if (t < 0.) {
				printf(" - ");
				t = -t;
				}
			else
				printf(" + ");
			if (t != 1.)
				printf("%g*", t);
			printf("x%d", *ov++);
			}
		}
	for(i = 0; i < n; ++i)
		if ((t = s[i]))
			printf("\ns[%d] = %g", i, t);
	printf("\n");
	}

 static void
dbprint2(EvalWorkspace *ew, range *r, pthread_t tno)
{
	Varval *V, *v;
	int i, n;
	linarg *la, **lap;
	real t, *w;

	lap = r->lap;
	n = r->n;
	w = ew->w;
	V = (Varval*)w;
	for(i = 0; i < n; ++i) {
		la = *lap++;
		v = V + la->u.v;
		if ((t = v->aO))
			printf("hv[%d] = %g\n", i, t);
		}
	printf("pshv_prod th %ld }\n", tno);
	}
#endif


 static int
range_weighted(ASL_pfgh *asl, Dvsel *d, range *r, int nobj, const real *ow, const real *y)
{
	/* Whether a function of range r has a nonzero weight, with the
	   arguments as pshv_prod_ASL uses them; sets *d for dv_needed.  A
	   range of functions that all have weight 0 (e.g., only objectives
	   other than nobj) adds nothing; its functions need not have been
	   evaluated at this x, so their defined variables (such as a min or
	   max) are not visited.  Some function of the range with a weight was
	   evaluated, which computed the shared defined variables of its kind:
	   anyc and anyo come from the range alone (cheaper than all of y). */
	psb_elem *b;
	int all, i;

	d->y = y;
	d->co = -1;
	d->ow = 0;
	d->no = d->noe = 0;
	if (nobj >= 0) {
		d->no = nobj;
		d->noe = nobj + 1;
		}
	else if (ow) {
		d->noe = n_obj;
		d->ow = ow;
		}
	d->anyc = d->anyo = 0;
	all = 1;
	for(b = r->refs; b; b = b->next) {
		if ((i = b->conno) < 0) {
			i = -2 - i;	/* conno = -2 - i for objective i */
			if (i == nobj || (ow && ow[i]))
				d->anyo = 1;
			else
				all = 0;
			}
		else if (y && y[i])
			d->anyc = 1;
		else
			all = 0;
		}
	/* 0: no weight; 1: some functions without weight (filter with */
	/* dv_needed); 2: all have weights (every defined variable of the */
	/* range was evaluated) */
	return d->anyc | d->anyo ? 2 - !all : 0;
	}

 void
pshv_prod_ASL(EvalWorkspace *ew, range *r, int nobj, const real *ow, const real *y)
{
	ASL_pfgh *asl;
	Varval *V, *v, *vp, *x;
	cexp *c;
	int *cei, *cei0, *ceie, *e, i, *o;
	linarg *la, **lap, **lape;
	lincoef *lc, *lce;
	linpart *L;
	ps_func *p;
	psb_elem *b;
	psg_elem *g;
	real *cscale, *s, owi, t, *w;
	Dvsel ds;
	int rw;
#ifdef DMG_DEBUG
	pthread_t tno;
#endif

	asl = (ASL_pfgh*)ew->asl;
	w = ew->w;
	V = (Varval*)w;
	vp = V + asl->i.defvar0;
	cscale = asl->i.lscale;
	owi = 1.;
	if (nobj >= 0 && nobj < n_obj) {
		if (ow) {
			if ((owi = ow[nobj]) == 0.)
				nobj = -1;
			ow = 0;
			}
		}
	if (ew->x0kind & ASL_need_funnel)
		funnelhes_ew_ASL(ew);
	s = &w[asl->P.dOscratch];
	lap = r->lap;
	lape = lap + r->n;
#ifdef DMG_DEBUG
	tno = pthread_self();
	dbprint1(asl, r, s, tno);
#endif
	while(lap < lape) {
		v = &V[(*lap++)->u.v];
		v->dO = *s++;
		v->adO = v->aO = 0.;
		}
	/* Only a range with defined variables needs the check (it costs a */
	/* walk of the range's functions on every call). */
	rw = 2;
	if (r->cei && !(rw = range_weighted(asl, &ds, r, nobj, ow, y)))
		return;	/* the defined variables may not be evaluated at this x */
	if ((cei = cei0 = r->cei)) {
		i = *cei0++;
		ceie = (cei = cei0) + i;
		do {
			i = *cei++;
			if (rw == 2 || dv_needed(asl, &ds, i))
				hv_fwd0(ew, cexps + i, &vp[i]);
			}
			while(cei < ceie);
		}
	for(b = r->refs; b; b = b->next) {
		if ((i = b->conno) < 0) {
			i = -2 - i;
			if (i == nobj)
				t = owi;
			else if (ow) {
				if (!(t = ow[i]))
					continue;
				}
			else
				continue;
			p = asl->P.ops;
			}
		else {
			if (!y || !(t = y[i]))
				continue;
			if (cscale)
				t *= cscale[i];
			p = asl->P.cps;
			}
		if (b->groupno) {
			p += i;
			g = p->g + (b->groupno - 1);
			if (asl->P.pshv_g1)
				t *= w[g->gm+1];
			}
		hv_elem(b, w, t);
		}
	while(cei > cei0) {
		i = *--cei;
		if (rw != 2 && !dv_needed(asl, &ds, i))
			continue;
		c = cexps + i;
		v = &vp[i];
		if ((t = v->aO) && (L = c->lp)) {
		    if ((la = c->la))
			V[la->u.v].aO += t * asl->P.dv[i].scale;
		    else {
			for(lc = L->lc, lce = lc + L->n; lc < lce; ++lc)
				V[lc->varno].aO += t * lc->coef;
			}
		    }
		if (c->hfun)
			funnel_back(ew, c, v, t);
		else if ((e = c->o.b))
			hv_back(e, w, t, v->adO);
		/* no derivative code: no contribution */
		}
#ifdef DMG_DEBUG
	dbprint2(ew, r, tno);
#endif
	}

 static void
hvd_eval(EvalWorkspace *ew, int co)
{
	/* For hvpcompd and hvpcomps: evaluate function co (co < 0: objective
	   -1 - co) and its gradient at the current x unless that was done.
	   These products do not use the funnels (hv_fwd0f(..., 0)): funnels
	   hold values of all shared defined variables, which need not be
	   computed at this x, and their code (hfg_fwd) lacks some ops. */
	ASL_pfgh *asl;
	int no, nx;
	ps_func *f;

	asl = (ASL_pfgh*)ew->asl;
	nx = ew->nxval;
	if (co >= 0) {
		if (co >= nlc)
			return;
		f = asl->P.cps + co;
		if (ew->ncxval[co] != nx)
			conpival_ew_ASL(ew, co, ew->Lastx, 0);
		if (f->g && ew->ncxgval[co] != nx)
			conpgrd_ew_ASL(ew, co, ew->Lastx, 0, 0);
		}
	else {
		if ((no = -1 - co) >= nlo)
			return;
		f = asl->P.ops + no;
		if (ew->noxval[no] != nx)
			objpval_ew_ASL(ew, no, ew->Lastx, 0);
		if (f->g && ew->noxgval[no] != nx)
			objpgrd_ew_ASL(ew, no, ew->Lastx, 0, 0);
		}
	}

 static int
intcmp(const void *a, const void *b)
{
	return *(const int*)a - *(const int*)b;
	}

 static int
dv_add(ASL_pfgh *asl, Psbinfo *pi, int *v, int n)
{
	/* Append to v the defined variables in pi->ce: the cells whose
	   values evaluating pi uses.  A segment of a split defined variable
	   counts as its variable, which hvpcompd passes with its segments;
	   linarg cells, which follow the defined variables, are left out. */
	int *ce, *cee, k, nc, nce;

	if (!(ce = pi->ce))
		return n;
	nc = asl->P.ncom;
	nce = nc + asl->P.ndvspout;
	for(cee = ce + *ce; ce < cee; ) {
		if ((k = *++ce) >= nce)
			continue;
		if (k >= nc)
			k = first_range(asl->P.dvsp0, nc, k);
		v[n++] = k;
		}
	return n;
	}

 static int *
dv_used(ASL_pfgh *asl, ps_func *f, int *np, int *pfree)
{
	/* The defined variables that evaluating function f uses (indices
	   < P.ncom, increasing, without repeats), from the ce lists of f and
	   its groups.  *pfree = 1 if the result is a new_mblk block for
	   del_mblk.  Without groups and split segments, f->pi.ce is copied
	   in O(n) without a sort (see below). */
	int c, *ce, dir, i, j, k, last, n, nc, nce, *v;
	psg_elem *g, *ge;

	*pfree = 0;
	n = f->pi.ce ? *f->pi.ce : 0;
	k = 0;
	for(g = f->g, ge = f->ge; g < ge; g++)
		if (g->pi.ce)
			k += *g->pi.ce;
	*np = 0;
	if (!(n + k))
		return 0;
	if (!k) {
		/* f->pi.ce without segments, in a monotone order (the */
		/* reader's compar1 order is decreasing): copy it in */
		/* increasing order, O(n), without a sort.  Linarg cells */
		/* (>= ncom + ndvspout) are left out.  The reader's lists */
		/* are strictly decreasing; the direction and repeat tests */
		/* are defensive: otherwise the sorting path below is used. */
		ce = f->pi.ce + 1;
		nc = asl->P.ncom;
		nce = nc + asl->P.ndvspout;
		dir = last = 0;
		for(i = j = 0; i < n; ++i) {
			if ((c = ce[i]) >= nce)
				continue;
			if (c >= nc || (j && c == last))
				break;	/* a segment or a repeat */
			if (j == 1)
				dir = c > last ? 1 : -1;
			else if (j > 1 && (c > last ? 1 : -1) != dir)
				break;
			last = c;
			++j;
			}
		if (i == n) {
			if (!j)
				return 0;
			v = (int*)new_mblk(htcl(j*sizeof(int)));
			*pfree = 1;
			for(i = k = 0; i < n; ++i)
				if ((c = ce[i]) < nc)
					v[k++] = c;
			if (dir < 0)
				for(i = 0, k = j - 1; i < k; ++i, --k) {
					c = v[i];
					v[i] = v[k];
					v[k] = c;
					}
			*np = j;
			return v;
			}
		}
	n += k;
	*pfree = 1;
	v = (int*)new_mblk(htcl(n*sizeof(int)));
	n = dv_add(asl, &f->pi, v, 0);
	for(g = f->g; g < ge; g++)
		n = dv_add(asl, &g->pi, v, n);
	qsort(v, n, sizeof(int), intcmp);
	for(i = j = 0; i < n; ++i)
		if (!j || v[i] != v[j-1])
			v[j++] = v[i];
	*np = j;
	return v;
	}

 void
hvpcompd_ew_ASL(EvalWorkspace *ew, real *hv, const real *p, int co)
	/* p = direction */
	/* hv = result */
	/* co >= 0: behave like hvpcomp_ASL with nobj = -1, ow = 0, y[i] = i == co ? 1. : 0. */
	/* co < 0: behave like hvpcomp_ASL with nobj = -1 - co, ow = 0, y = 0 */
{
	ASL *a;
	ASL_pfgh *asl;
	Varval *V, *v, *vp, *x, *x1;
	cexp *c, *c1;
	cgrad *cg, *cg0;
	int *dvsp0, *e, gm, i0, i1, j, kp, n, ndv, no, nov, *ndvsp, nx, *ov, *ove, oxk;
	linarg *la;
	lincoef *lc, *lce;
	linpart *L;
	ograd *og, *og0;
	ps_func *f;
	psb_elem *b, *be;
	psg_elem *g, *ge;
	real g1, g2, *oc, *s, t, t2, *p0, *w;
	int dk, *dl, dlfree, ndl;
	varno_t i;

#ifdef IGNORE_BOGUS_WARNINGS
	c = 0;
	dvsp0 = ndvsp = 0;
	x1 = 0;
#endif
	asl = (ASL_pfgh*)(a = ew->asl);
	ASL_CHECK(a, ASL_read_pfgh, "hvpcompi");
	++ew->stats.hesvec;
	w = ew->w;
	V = (Varval*)w;
	vp = (Varval*)ew->dv;
	if (ew->x0kind & (ASL_first_x | ASL_redo_x)) {
		/* ASL_redo_x: an evaluation error at Lastx; evaluate */
		/* there again, so the error is reported again */
		if (!(ew->x0kind & ASL_first_x))
			s = ew->Lastx;
		else if (!(s = X0))
			memset(s = ew->Lastx, 0, n_var*sizeof(real));
		xp_check_ASL(ew, s);
		ew->x0kind &= ~ASL_first_x;
		}
	nx = ew->nxval;
	oxk = ew->x0kind;
	ew->x0kind |= ASL_x_known;
	hvd_eval(ew, co);
	/* with a fixed-variable mask, zero the direction's fixed components */
	if (fixed_on(ew))
		p = fixed_direction_ASL(ew, p);

	p0 = 0;
	cg0 = 0;
	og0 = 0;
	n = c_vars >= o_vars ? c_vars : o_vars;
	/* p0 (vscale) is indexed by variable numbers < n_var, which */
	/* mpec_adjust (ASL_cc_simplify) raises above c_vars and o_vars */
	if (n < n_var)
		n = n_var;
	t2 = 1.;
	memset(hv, 0, n_var*sizeof(real));
	for(la = asl->P.lalist; la; la = la->lnext) {
		ov = la->ov;
		ove = ov + la->nnz;
		oc = la->oc;
		t = p[*ov]**oc++;
		while(++ov < ove)
			t += p[*ov]**oc++;
		x = &V[la->u.v];
		x->dO = t;
		x->aO = x->adO = 0;
		}
	if (co >= 0) {
		if (co >= nlc) {
			if (!(oxk & ASL_x_known))	/* as at the end */
				ew->x0kind &= ~ASL_x_known;
			return;
			}
		f = asl->P.cps + co;
		if ((s = asl->i.lscale))
			t2 = s[co];
		cg = cg0 = Cgrad[co];
		if ((s = asl->i.vscale)) {
			kp = htcl(n*sizeof(real));
			p0 = (real*)new_mblk(kp);
			for(; cg; cg = cg->next) {
				i = cg->varno;
				x = V + i;
				x->dO = p0[i] = p[i]*s[i];
				x->aO = x->adO = 0.;
				}
			p = p0;
			}
		else {
			for(; cg; cg = cg->next) {
				i = cg->varno;
				x = V + i;
				x->dO = p[i];
				x->aO = x->adO = 0.;
				}
			}
		}
	else {
		no = -1 - co;
		if (no >= nlo) {
			if (!(oxk & ASL_x_known))	/* as at the end */
				ew->x0kind &= ~ASL_x_known;
			return;
			}
		f = asl->P.ops + no;
		og = og0 = Ograd[no];
		if ((s = asl->i.vscale)) {
			kp = htcl(n*sizeof(real));
			p0 = (real*)new_mblk(kp);
			for(; og; og = og->next) {
				i = og->varno;
				x = V + i;
				x->dO = p0[i] = p[i]*s[i];
				x->aO = x->adO = 0.;
				}
			p = p0;
			}
		else {
			for(; og; og = og->next) {
				i = og->varno;
				x = V + i;
				x->dO = p[i];
				x->aO = x->adO = 0.;
				}
			}
		}
	if (ew->Derrs) {
		if (!(oxk & ASL_x_known))	/* keep the flags set or cleared */
			ew->x0kind &= ~ASL_x_known;	/* by hvd_eval's evaluations */
		deriv_errchk_ASL(ew, co, 1, 3);
		ew->x0kind |= ASL_x_known;
		}
	dl = 0;
	dlfree = ndl = 0;
	if ((ndv = asl->P.ncom)) {
		dvsp0 = asl->P.dvsp0;
		ndvsp = asl->P.ndvsp;
		x1 = (Varval*)ew->dv;
		c = cexps;
		/* only the defined variables of this function: the others */
		/* need not have values at this x, and passing them costs */
		dl = dv_used(asl, f, &ndl, &dlfree);
		for(dk = 0; dk < ndl; ++dk) {
			j = dl[dk];
			if (j < ndv && (i1 = ndvsp[j])) {
				i1 += (i0 = dvsp0[j]);
				do hv_fwd0f(ew, c + i0, &vp[i0], 0);
				   while(++i0 < i1);
				}
			hv_fwd0f(ew, c + j, vp + j, 0);
			}
		}
	for(b = f->pi.b, be = f->pi.be; b < be; b++)
		hv_elem(b, w, t2);
	for(g = f->g, ge = f->ge; g < ge; g++) {
		gm = g->gm;
		g1 = w[gm + 1];
		for(b = g->pi.b, be = g->pi.be; b < be; b++)
			hv_elem(b, w, t2*g1);
		if ((g2 = w[gm+2]) && (nov = g->nov) > 0) {
			ov = g->ov;
			oc = w + gm + 3;
			t = oc[0] * p[*ov];
			for(j = 1; j < nov; ++j)
				t  += oc[j] * p[ov[j]];
			t *= t2*g2;
			for(j = 0; j < nov; ++j)
				V[ov[j]].aO += t*oc[j];
			}
		}
	for(dk = ndl; --dk >= 0; ) {
		j = dl[dk];
		c1 = c + j;
		x = x1 + j;
		if ((t = x->aO) && (L = c1->lp))
			for(lc = L->lc, lce = lc + L->n; lc < lce; ++lc)
				V[lc->varno].aO += t * lc->coef;
		x = x1 + j;
		if (c1->hfun && !c1->o.f)	/* as in hv_fwd0f(..., 0) */
			funnel_back(ew, c1, x, t);
		else if ((e = c1->o.b))
			hv_back(e, w, t, x->adO);
		/* no derivative code: no contribution */
		/* The segments of a split defined variable come after the
		 * variable itself: its backward pass sets their adjoints. */
		if (j < ndv && (i1 = ndvsp[j])) {
			i1 += i0 = dvsp0[j];
			do {
				v = &vp[--i1];
				c1 = c + i1;
				if ((t = v->aO) && (L = c1->lp))
					for(lc = L->lc, lce = lc + L->n; lc < lce; ++lc)
						V[lc->varno].aO += t * lc->coef;
				if (c1->hfun && !c1->o.f)
					funnel_back(ew, c1, v, t);
				else if ((e = c1->o.b))
					hv_back(e, w, t, v->adO);
				/* no derivative code: no contribution */
				} while(i1 > i0);
			}
		}
	for(la = asl->P.lalist; la; la = la->lnext)
		if ((t = V[la->u.v].aO)) {
			ov = la->ov;
			ove = ov + la->nnz;
			oc = la->oc;
			do V[*ov++].aO += t**oc++;
				while(ov < ove);
			}
	if ((cg = cg0)) {
		if (s) {
			while(cg) {
				i = cg->varno;
				hv[i] = s[i]*V[i].aO;
				cg = cg->next;
				}
			}
		else {
			while(cg) {
				i = cg->varno;
				hv[i] = V[i].aO;
				cg = cg->next;
				}
			}
		}
	else {
		og = og0;
		if (s) {
			while(og) {
				i = og->varno;
				hv[i] = s[i]*V[i].aO;
				og = og->next;
				}
			}
		else {
			while(og) {
				i = og->varno;
				hv[i] = V[i].aO;
				og = og->next;
				}
			}
		}
	if (p0)
		del_mblk(p0);
	if (dlfree)
		del_mblk(dl);
	if (!(oxk & ASL_x_known))	/* x was not known to the caller: */
		ew->x0kind &= ~ASL_x_known;	/* do not leave it known */
	if (fixed_zero(ew))
		fixed_vector_ASL(ew, hv);
	}

/* Variant of hvpcompd_ew_ASL that has a final nerror argument, working
   similarly to the final nerror argument to objval_(), etc. */

 void
hvpcompde_ew_ASL(EvalWorkspace *ew, real *hv, const real *p, int co, fint *nerror)
{
	Jmp_buf **Jp, *Jsave, b;
	int xk;

	if (!nerror) {	/* as without nerror: an error ends the run */
		hvpcompd_ew_ASL(ew, hv, p, co);
		return;
		}
	Jp = !nerror || *nerror >= 0 ? &ew->err_jmpw : &ew->err_jmpw1;
	Jsave = *Jp;
	*Jp = &b;
	*nerror = 0;
	xk = ew->x0kind & ASL_x_known;	/* the caller's x-known state */
	if (setjmp(b.jb)) {
		*nerror = 1;
		if (!xk)	/* x not left known by the interrupted call */
			ew->x0kind &= ~ASL_x_known;
		}
	else
		hvpcompd_ew_ASL(ew, hv, p, co);
	*Jp = Jsave;
	}

 varno_t
hvpcomps_ew_ASL(EvalWorkspace *ew, real *hv, const real *p, int co, varno_t nz, varno_t *z)
	/* p = direction */
	/* hv = result */
	/* co >= 0: behave like hvpcomp_ASL with nobj = -1, ow = 0, y[i] = i == co ? 1. : 0. */
	/* co < 0: behave like hvpcomp_ASL with nobj = -1 - co, ow = 0, y = 0 */
	/* Indices of up to nz nonzeros of the Hessian-vector product are stored in z. */
	/* The number of such nonzeros is returned (even if > nz). */
{
	ASL *a;
	ASL_pfgh *asl;
	Varval *V, *v, *vp, *x, *x1;
	cexp *c, *c1;
	cgrad *cg, *cg0;
	int *dvsp0, *e, gm, i0, i1, j, kp, n, ndv, *ndvsp, no, nov, nx, *ov, *ove, oxk;
	linarg *la;
	lincoef *lc, *lce;
	linpart *L;
	ograd *og, *og0;
	ps_func *f;
	psb_elem *b, *be;
	psg_elem *g, *ge;
	real g1, g2, *hv0 = hv, *hve, *oc, *p0, *s, t, t2, *vscale, *w;
	int dk, *dl, dlfree, ndl;
	varno_t F, i, rv, *ze;

#ifdef IGNORE_BOGUS_WARNINGS
	c = 0;
	dvsp0 = ndvsp = 0;
#endif
	asl = (ASL_pfgh*)(a = ew->asl);
	ASL_CHECK(a, ASL_read_pfgh, "hvpcompi");
	++ew->stats.hesvec;
	w = ew->w;
	V = (Varval*)w;
	vp = (Varval*)ew->dv;
	if (ew->x0kind & (ASL_first_x | ASL_redo_x)) {
		/* ASL_redo_x: an evaluation error at Lastx; evaluate */
		/* there again, so the error is reported again */
		if (!(ew->x0kind & ASL_first_x))
			s = ew->Lastx;
		else if (!(s = X0))
			memset(s = ew->Lastx, 0, n_var*sizeof(real));
		xp_check_ASL(ew, s);
		ew->x0kind &= ~ASL_first_x;
		}
	nx = ew->nxval;
	oxk = ew->x0kind;
	ew->x0kind |= ASL_x_known;
	hvd_eval(ew, co);
	/* with a fixed-variable mask, zero the direction's fixed components */
	if (fixed_on(ew))
		p = fixed_direction_ASL(ew, p);

	p0 = 0;
	cg0 = 0;
	og0 = 0;
	n = c_vars >= o_vars ? c_vars : o_vars;
	/* p0 (vscale) is indexed by variable numbers < n_var, which */
	/* mpec_adjust (ASL_cc_simplify) raises above c_vars and o_vars */
	if (n < n_var)
		n = n_var;
	t2 = 1.;
	memset(hv, 0, n_var*sizeof(real));
	for(la = asl->P.lalist; la; la = la->lnext) {
		ov = la->ov;
		ove = ov + la->nnz;
		oc = la->oc;
		t = p[*ov]**oc++;
		while(++ov < ove)
			t += p[*ov]**oc++;
		x = &V[la->u.v];
		x->dO = t;
		x->aO = x->adO = 0;
		}
	no = -1 - co;
	if (co >= 0) {
		if (co >= nlc) {
			if (!(oxk & ASL_x_known))	/* as at the end */
				ew->x0kind &= ~ASL_x_known;
			return 0;
			}
		f = asl->P.cps + co;
		if ((s = asl->i.lscale))
			t2 = s[co];
		cg = cg0 = Cgrad[co];
		if ((vscale = asl->i.vscale)) {
			kp = htcl(n*sizeof(real));
			p0 = (real*)new_mblk(kp);
			for(; cg; cg = cg->next) {
				i = cg->varno;
				x = V + i;
				x->dO = p0[i] = p[i]*vscale[i];
				x->aO = x->adO = 0.;
				}
			p = p0;
			}
		else {
			for(; cg; cg = cg->next) {
				i = cg->varno;
				x = V + i;
				x->dO = p[i];
				x->aO = x->adO = 0.;
				}
			}
		}
	else {
		if (no >= nlo) {
			if (!(oxk & ASL_x_known))	/* as at the end */
				ew->x0kind &= ~ASL_x_known;
			return 0;
			}
		f = asl->P.ops + no;
		og = og0 = Ograd[no];
		if ((vscale = asl->i.vscale)) {
			kp = htcl(n*sizeof(real));
			p0 = (real*)new_mblk(kp);
			for(; og; og = og->next) {
				i = og->varno;
				x = V + i;
				x->dO = p0[i] = p[i]*vscale[i];
				x->aO = x->adO = 0.;
				}
			p = p0;
			}
		else {
			for(; og; og = og->next) {
				i = og->varno;
				x = V + i;
				x->dO = p[i];
				x->aO = x->adO = 0.;
				}
			}
		}
	if (ew->Derrs) {
		if (!(oxk & ASL_x_known))	/* keep the flags set or cleared */
			ew->x0kind &= ~ASL_x_known;	/* by hvd_eval's evaluations */
		deriv_errchk_ASL(ew, co, 1, 3);
		ew->x0kind |= ASL_x_known;
		}
	dl = 0;
	dlfree = ndl = 0;
	if ((ndv = asl->P.ncom)) {
		dvsp0 = asl->P.dvsp0;
		ndvsp = asl->P.ndvsp;
		c = cexps;
		/* only the defined variables of this function: the others */
		/* need not have values at this x, and passing them costs */
		dl = dv_used(asl, f, &ndl, &dlfree);
		for(dk = 0; dk < ndl; ++dk) {
			j = dl[dk];
			if (j < ndv && (i1 = ndvsp[j])) {
				i1 += i0 = dvsp0[j];
				do hv_fwd0f(ew, c + i0, &vp[i0], 0);
				   while(++i0 < i1);
				}
			hv_fwd0f(ew, c + j, vp + j, 0);
			}
		}
	for(b = f->pi.b, be = f->pi.be; b < be; b++)
		hv_elem(b, w, t2);
	for(g = f->g, ge = f->ge; g < ge; g++) {
		gm = g->gm;
		g1 = w[gm + 1];
		for(b = g->pi.b, be = g->pi.be; b < be; b++)
			hv_elem(b, w, t2*g1);
		if ((g2 = w[gm+2]) && (nov = g->nov) > 0) {
			ov = g->ov;
			oc = w + gm + 3;
			t = oc[0] * p[*ov];
			for(j = 1; j < nov; ++j)
				t += oc[j] * p[ov[j]];
			t *= t2*g2;
			for(j = 0; j < nov; ++j)
				V[ov[j]].aO += t*oc[j];
			}
		}
	for(dk = ndl; --dk >= 0; ) {
		j = dl[dk];
		c1 = c + j;
		x1 = vp + j;
		if ((t = x1->aO) && (L = c1->lp))
			for(lc = L->lc, lce = lc + L->n; lc < lce; ++lc)
				V[lc->varno].aO += t * lc->coef;
		if (c1->hfun && !c1->o.f)	/* as in hv_fwd0f(..., 0) */
			funnel_back(ew, c1, x1, t);
		else if ((e = c1->o.b))
			hv_back(e, w, t, x1->adO);
		/* no derivative code: no contribution */
		/* The segments of a split defined variable come after the
		 * variable itself: its backward pass sets their adjoints. */
		if (j < ndv && (i1 = ndvsp[j])) {
			i1 += i0 = dvsp0[j];
			do {
				v = &vp[--i1];
				c1 = c + i1;
				if ((t = v->aO) && (L = c1->lp))
					for(lc = L->lc, lce = lc + L->n; lc < lce; ++lc)
						V[lc->varno].aO += t * lc->coef;
				if (c1->hfun && !c1->o.f)
					funnel_back(ew, c1, v, t);
				else if ((e = c1->o.b))
					hv_back(e, w, t, v->adO);
				/* no derivative code: no contribution */
				} while(i1 > i0);
			}
		}
	for(la = asl->P.lalist; la; la = la->lnext) {
		if ((t = V[la->u.v].aO)) {
			ov = la->ov;
			ove = ov + la->nnz;
			oc = la->oc;
			do V[*ov++].aO += t**oc++;
				while(ov < ove);
			}
		}
	rv = 0;
	if ((ze = z))
		ze += nz;
	if ((hve = hv))
		hve += nz;
	F = Fortran;
	if ((cg = cg0)) {
		if (!hv) {
			while(cg) {
				++rv;
				if (z < ze)
					*z++ = cg->varno;
				cg = cg->next;
				}
			}
		else if (vscale) {
			while(cg) {
				++rv;
				i = cg->varno;
				if (z < ze)
					*z++ = F + i;
				if (hv < hve)
					*hv++ = vscale[i]*V[i].aO;
				cg = cg->next;
				}
			}
		else {
			while(cg) {
				++rv;
				i = cg->varno;
				if (z < ze)
					*z++ = F + i;
				if (hv < hve)
					*hv++ = V[i].aO;
				cg = cg->next;
				}
			}
		}
	else {
		og = Ograd[no];
		if (!hv) {
			while(og) {
				++rv;
				if (z < ze)
					*z++ = og->varno;
				og = og->next;
				}
			}
		else if (vscale) {
			while(og) {
				++rv;
				i = og->varno;
				if (z < ze)
					*z++ = F + i;
				if (hv < hve)
					*hv++ = vscale[i]*V[i].aO;
				og = og->next;
				}
			}
		else {
			while(og) {
				++rv;
				i = og->varno;
				if (z < ze)
					*z++ = F + i;
				if (hv < hve)
					*hv++ = V[i].aO;
				og = og->next;
				}
			}
		}
	if (p0)
		del_mblk(p0);
	if (dlfree)
		del_mblk(dl);
	if (!(oxk & ASL_x_known))	/* x was not known to the caller: */
		ew->x0kind &= ~ASL_x_known;	/* do not leave it known */
	/* hv has advanced; hv0 is the start.  A null hv0 is an index-only */
	/* query, which the !hv branches above provide for; the memset at */
	/* the start does not allow it yet, but nothing is to be zeroed. */
	if (fixed_zero(ew) && hv0)
		fixed_product_ASL(ew, hv0, nz, cg0, og0);
	return rv;
	}

/* Variant of hvpcomps_ew_ASL that has a final nerror argument, working
   similarly to the final nerror argument to objval_(), etc. */

 varno_t
hvpcompse_ew_ASL(EvalWorkspace *ew, real *hv, const real *p, int co, varno_t nz, varno_t *z, fint *nerror)
{
	Jmp_buf **Jp, *Jsave, b;
	int xk;
	varno_t rv;

	if (!nerror)	/* as without nerror: an error ends the run */
		return hvpcomps_ew_ASL(ew, hv, p, co, nz, z);
	Jp = !nerror || *nerror >= 0 ? &ew->err_jmpw : &ew->err_jmpw1;
	Jsave = *Jp;
	*Jp = &b;
	*nerror = 0;
	rv = 0;
	xk = ew->x0kind & ASL_x_known;	/* the caller's x-known state */
	if (setjmp(b.jb)) {
		*nerror = 1;
		if (!xk)	/* x not left known by the interrupted call */
			ew->x0kind &= ~ASL_x_known;
		}
	else
		rv = hvpcomps_ew_ASL(ew, hv, p, co, nz, z);
	*Jp = Jsave;
	return rv;
	}

#ifdef __cplusplus
}
#endif

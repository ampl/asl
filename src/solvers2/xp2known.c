/*******************************************************************
Copyright (C) 2017, 2020 AMPL Optimization, Inc.; written by David M. Gay.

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
#include "opno2.h" /* for Varval */

#ifdef __cplusplus
extern "C" {
#endif

 typedef struct Umultinfo Umultinfo;

#ifdef ALLOW_OPENMP
#include <omp.h>
#define NO_PTHREADS
#endif
#ifdef NO_PTHREADS
#define PTHREADS(x)
#define pthread_mutex_lock(t) /*nothing*/
#define pthread_mutex_unlock(t) /*nothing*/
#ifndef ALLOW_OPENMP
#undef MULTIPLE_THREADS
#endif
#else
#define PTHREADS(x) x
#undef MULTIPLE_THREADS
#define MULTIPLE_THREADS
#include <pthread.h>
#endif

#ifdef MULTIPLE_THREADS
/* Threaded hvinit (hesvecth > 1 and sph_opts & 256).  A ParHvInit block */
/* belongs to one EvalWorkspace (ew->parhvinit) and lives until ASL_free */
/* (M1alloc).  tpv1[0] is the caller's thread, evaluating in ew itself; */
/* tpv1[j], j >= 1, evaluate in copies of ew (hvi_helpers).  All write */
/* the Hessians of their ranges into the caller's w, at w + r->hest: */
/* the ranges are disjoint, so the writes do not overlap (#67). */
 typedef struct {
	ParHvInit *tp;		/* the shared block */
	int tno;		/* thread number, 0 = the caller */
	EvalWorkspace *ew;	/* where this thread evaluates */
	Umultinfo *u;		/* scratch for bigUmult, */
				/* freed after the threads are done */
	int i, ie;		/* ranges rv[i], ..., rv[ie-1] to do, */
				/* from hvitodo */
	} Thparshv2;

struct ParHvInit {
	ASL_pfgh *asl;
	EvalWorkspace *ew;	/* the caller's, = tpv1[0].ew */
	range **rv;		/* the nr ranges with a stored Hessian, */
				/* in ihi order (hvi_ranges) */
	int nr;
	int next;		/* rv[next]: the next range to hand out, */
				/* under the mutex or omp critical */
	int m;			/* threads of this call */
	Thparshv2 *tpv1;
	PTHREADS(pthread_mutex_t mutex;)
	PTHREADS(pthread_t* T;)
	int thpv1max;		/* number of tpv1 structures */
	real *p;		/* not used */
	/* ow, y, nobj: this call's arguments, set on every call (#69) */
	real *ow;
	real *y;
	int nobj;
	real *W;		/* ew->w (hvi_range uses tp->ew->w) */
	real align;		/* make sure (ParHvInit*)+1 is properly aligned */
	};
extern void wk_init_ASL(real*, int*, real);
extern EvalWorkspace *ewalloc4_ASL(ASL_pfgh *, EvalWorkspace *);
#endif

extern void dv_comp_ASL(EvalWorkspace*, int, int);

/* Invalidate now, refresh at the next evaluation under its error handler.
 * ASL_redo_x forces xp_check even for Lastx. Keep the first-point rule. */
 void
xp_invalidate_ASL(EvalWorkspace *ew)
{
	ew->x0kind = (ew->x0kind & ~ASL_x_known) | ASL_redo_x;
	ew->ihdcur = 0;
	if (ew->Derrs)
		deriv_errclear_ASL(ew);
	}

 int
xp_check_ASL(EvalWorkspace *ew, const real *x)
{
	ASL_pfgh *asl;
	Varval *V;
	int *ov, *ove, *vm;
	linarg *la;
	real *oc, t, *vscale, *w, *xe;

	asl = (ASL_pfgh*)ew->asl;
	if (!(ew->x0kind & (ASL_first_x | ASL_redo_x))
	 && !memcmp(ew->Lastx, x, x0len)) {
		++ew->stats.oldx;
		return 0;
		}
	++ew->stats.newx;
	if (ew->Derrs)
		deriv_errclear_ASL(ew);
	ew->wantderiv = want_derivs;
	if (x != ew->Lastx)	/* ASL_redo_x: evaluating at Lastx itself */
		memcpy(ew->Lastx, x, x0len);
	ew->nxval++;
	ew->ihdcur = 0;
	/* ASL_redo_x until the shared defined variables are */
	/* computed: after an error there, a call at this x */
	/* computes them again and reports the error again */
	ew->x0kind = asl->i.x0kindinit | ASL_redo_x;
	xe = (real*)((char*)x + x0len);
	V = (Varval*)(w = ew->w);
	vscale = asl->i.vscale;
	if ((vm = asl->i.vmap)) {
		if (vscale)
			while(x < xe)
				V[*vm++].O = *vscale++ * *x++;
		else
			while(x < xe)
				V[*vm++].O = *x++;
		}
	else {
		if (vscale)
			while(x < xe)
				(V++)->O = *vscale++ * *x++;
		else
			while(x < xe)
				(V++)->O = *x++;
		V = (Varval*)w;
		}

	for(la = asl->P.lalist; la; la = la->lnext) {
		oc = la->oc;
		ov = la->ov;
		ove = ov + la->nnz;
		t = V[*ov].O**oc;
		while(++ov < ove)
			t += V[*ov].O**++oc;
		V[la->u.v].O = t;
		}
	errno = 0;
	if (comb)
		dv_comp_ASL(ew, 0, comb);
	ew->x0kind &= ~ASL_redo_x;
	return 1;
	}

 int
xp2known_ew_ASL(EvalWorkspace *ew, const real *X, fint *nerror)
{
	ASL *a;
	Jmp_buf err_jmp0, *Jsave;
	int ij, rc;

	a = ew->asl;
	ASL_CHECK(a, ASL_read_pfgh, "xp2known");
	rc = 1;
	if (ew->x0kind & ASL_xknown_ignore)
		goto ret;
	Jsave = ew->err_jmpw;
	if (nerror && *nerror >= 0) {
		ew->err_jmpw = &err_jmp0;
		ij = setjmp(err_jmp0.jb);
		if ((*nerror = ij))
			goto done;
		}
	errno = 0;	/* in case f77 set errno opening files */
	rc = xp_check_ASL(ew, X);
	ew->x0kind |= ASL_x_known;
 done:
	ew->err_jmpw = Jsave;
 ret:
	return rc;
	}

 struct
Umultinfo {
	Umultinfo *next;
	int *ov, *ov1, *ove;
	real *oc, *oc1;
	int i, v;
	};

 static void
bigUmult(EvalWorkspace *ew, real *h, range *r, int nobj, const real *ow, Umultinfo *u, const real *y)
{
	ASL_pfgh *asl;
	Umultinfo *u0, *u1, *ue, **utodo, **utodoi;
	Varval *V, *v;
	int *imap, *iv;
	int i, j, n, nv, *ov, *ove;
	linarg *la, **lap;
	real *oc, *s, t, *w;

	asl = (ASL_pfgh*)ew->asl;
	w = ew->w;
	V = (Varval*)w;
	s = w + asl->P.dOscratch;
	utodo = utodoi = (Umultinfo**)(w + asl->P.utodo);
	n = r->n;
	u0 = u;
	imap = (int*)(u + n);
	iv = r->ui;
	nv = r->nv;
	for(i = 0; i < nv; i++) {
		imap[j = *iv++] = i;
		utodo[j] = 0;
		}
	lap = r->lap;
	for(i = 0; i < n; i++) {
		la = *lap++;
		u->v = la->u.v;
		u->i = i;
		u->ove = (u->ov = u->ov1 = la->ov) + la->nnz;
		u->oc = u->oc1 = la->oc;
		utodoi = utodo + *la->ov;
		u->next = *utodoi;
		*utodoi = u++;
		}
	ue = u;
	iv = r->ui;
	for(i = 0; i < nv; i++) {
		utodoi = utodo + *iv++;
		u1 = *utodoi;
		*utodoi = 0;
		for(u = u1; u; u = u->next)
			s[u->i] = *u->oc1;
		v = V + i;
		v->dO = 1.;
		v->aO = v->adO = 0.;
		pshv_prod_ASL(ew, r, nobj, ow, y);
		v->dO = 0.;
		h += i;
		for(j = 0; j <= i; j++)
			h[j] = 0.;
		while((u = u1)) {
			u1 = u->next;
			s[u->i] = 0.;
			if ((ov = u->ov1 + 1) < u->ove) {
				u->ov1 = ov;
				++u->oc1;
				utodoi = utodo + *ov;
				u->next = *utodoi;
				*utodoi = u;
				}
			}
		for(u = u0; u < ue; u++) {
			if ((t = V[u->v].aO)) {
				ov = u->ov;
				oc = u->oc;
				ove = u->ove;
				for(; ov < ove && (j = imap[*ov]) <= i; ++ov)
					h[j] += t**oc++;
				}
			}
		}
	}

#ifdef MULTIPLE_THREADS
/* The ranges with a stored Hessian, group by group along the ihi */
/* list up to the last group, whose ranges (dimension above ihd_limit) */
/* have none (hest == 0): tstart4 would write theirs at w + 0, over x. */
 static void
hvi_ranges(ASL_pfgh *asl, ParHvInit *tp)
{
	Ihinfo *ihi;
	range *r, **rv;

	tp->rv = rv = (range**)M1alloc(asl->P.nran*sizeof(range*));
	for(ihi = asl->P.ihi1; ihi && (r = ihi->r) && r->hest; ihi = ihi->next)
		for(; r; r = r->rlist.prev)
			*rv++ = r;
	tp->nr = (int)(rv - tp->rv);
	}

/* The next chunk of ranges for thread tp1, under the mutex or omp */
/* critical: about 1/(2m) of the ranges left, at least one (a guided */
/* self-scheduling with half its chunks, close to factoring: Hummel, */
/* Schonberg, Flynn, CACM 35(8), 1992), so that a few dozen hand-outs */
/* do (64-88 on models of 8000-200000 ranges with 4 threads), and the last */
/* chunks are small enough to balance the threads.  Each range's */
/* Hessian has its own place, so which thread computes it does not */
/* change the result. */
 static int
hvitodo(ParHvInit *tp, Thparshv2 *tp1)
{
	int i, k;

	if ((i = tp->next) >= tp->nr)
		return 0;
	if ((k = (tp->nr - i) / (2*tp->m)) < 1)
		k = 1;
	tp1->i = i;
	tp1->ie = tp->next = i + k;
	return 1;
	}

/* Workspaces of helper threads 1, ..., m-1: copies of the caller's (ew), */
/* made here before the threads start: made by the threads themselves, */
/* they would race with worker 0, which works in ew itself meanwhile. */
 static void
hvi_helpers(ASL_pfgh *asl, EvalWorkspace *ew, Thparshv2 *tp1, int m)
{
	int j;

	/* The funnels of this x first: helpers compute range Hessians */
	/* from their copy and never compute funnels themselves. */
	if (ew->x0kind & ASL_need_funnel)
		funnelhes_ew_ASL(ew);
	for(j = 1; j < m; ++j) {
		if (!tp1[j].ew) {
			tp1[j].ew = ewalloc4_ASL(asl, ew);
			}
		else	/* on every call: a helper's copy is not tracked */
			/* against x (its nxval is never updated) */
			memcpy(tp1[j].ew->w, ew->w, asl->i.wlen);
		}
	}

/* Range r's Hessian, computed in thread tp1's workspace, stored in */
/* the caller's (W + r->hest). */
 static void
hvi_range(ParHvInit *tp, Thparshv2 *tp1, range *r)
{
	ASL_pfgh *asl;
	EvalWorkspace *ew;
	Umultinfo *u;
	Varval *V, *v;
	int i, n1, nobj, *ov, *ove, *ui, *uie;
	linarg *la, **lap, **lap1, **lape;
	real *W, *h, *oc, *ow, *s, *si, *w, *y;

	ow = tp->ow;
	y = tp->y;
	nobj = tp->nobj;
	asl = tp->asl;
	/* The range Hessians go to the caller's workspace (tp->ew); */
	/* helpers work in copies of it (hvi_helpers). */
	W = tp->ew->w;
	ew = tp1->ew;
	w = ew->w;
	V = (Varval*)w;
	s = w + asl->P.dOscratch;
	for(ui = r->ui, uie = ui + r->nv; ui < uie; ++ui) {
		v = V + *ui;
		v->aO = v->dO = v->adO = 0.;
		}
	h = W + r->hest;
	if ((n1 = r->n) < r->nv) {
		si = s;
		lape = lap = r->lap;
		for(i = 0; i < n1; i++) {
			*si = 1.;
			la = *lape++;
			oc = la->oc;
			ov = la->ov;
			for(ove = ov + la->nnz; ov < ove; ++ov) {
				v = V + *ov;
				v->dO = *oc++;
				v->aO = v->adO = 0.;
				}
			pshv_prod_ASL(ew, r, nobj, ow, y);
			for(ov = la->ov; ov < ove; ++ov)
				V[*ov].dO = 0.;
			*si++ = 0;
			lap1 = lap;
			do *h++ = V[(*lap1++)->u.v].aO;
			   while(lap1 < lape);
			}
		}
	else {
		if (!(u = tp1->u))
			tp1->u = u = (Umultinfo*)new_mblk(asl->P.krnmax);
		bigUmult(ew, h, r, nobj, ow, u, y);
		}
	}

 static void*
tstart4(void *arg)
{
	ParHvInit *tp;
	Thparshv2 *tp1;
	int i, j;

	tp1 = arg;
	tp = tp1->tp;
	do {
		for(i = tp1->i; i < tp1->ie; ++i)
			hvi_range(tp, tp1, tp->rv[i]);
		pthread_mutex_lock(&tp->mutex);
#ifdef ALLOW_OPENMP
#pragma omp critical
 {
#endif
		j = hvitodo(tp,tp1);
		pthread_mutex_unlock(&tp->mutex);
#ifdef ALLOW_OPENMP
 }
#endif
		} while(j);
	return 0;
	}
#endif

 void
hvpinit_nc_ASL(EvalWorkspace *ew, int ndhmax, int nobj, const real *ow, const real *y)
{
	ASL_pfgh *asl;
	Ihinfo *ihi;
	Umultinfo *u;
	Varval *V, *v;
	int i, ihc, n1, *ov, *ove, *ui, *uie;
	linarg *la, **lap, **lap1, **lape;
	range *r;
	real *h, *oc, *s, *si, *w;
#ifdef MULTIPLE_THREADS
	ParHvInit *phvi;
	Thparshv2 *tp1, *tp1e;
	int j, m, maxit = 1;
	PTHREADS(pthread_t *T;)
	real *W;
#ifndef ALLOW_OPENMP
	Thparshv2 *tpi;
	int it;
	void *rc;
#endif
#endif

	asl = (ASL_pfgh*)ew->asl;
	ew->nhvprod = 0;
	ihc = 0;
	if (ndhmax > asl->P.ihdmax)
		ndhmax = asl->P.ihdmax;
	if ((ew->ndhmax = ndhmax) <= 0)
		goto done;
	if (!(ihi = asl->P.ihi1) || ndhmax < asl->P.ihdmin)
		return;
	if (nobj < 0 || nobj >= n_obj)
		nobj = -1;
	w = ew->w;
	V = (Varval*)w;
#ifdef MULTIPLE_THREADS
	/* at most one thread per range; serial for hesvecth < 2 (also */
	/* negative: nran is a size_t, so compare only m > 1) */
	if ((m = ASL_helper_threads(asl->P.hesvecth)) > 1
	 && (size_t)m > asl->P.nran)
		m = (int)asl->P.nran;
	/* Threaded only with sph_opts & 256: by default the internal */
	/* Hessians are computed serially, which was faster on a large */
	/* example. */
	if (m < 2 || !(asl->P.sph_opts & 256))
		m = 0;
	else {
		if ((phvi = ew->parhvinit) && m <= phvi->thpv1max)
			goto have_phvi;
		/* A smaller block from an earlier call is left to ASL_free: */
		/* M1alloc recorded it, so free() here would free it twice. */
		/* So are its helper workspaces: the new block makes new ones. */
		ew->parhvinit = phvi = (ParHvInit*)M1alloc(sizeof(ParHvInit)
							+ m*(sizeof(Thparshv2)
							PTHREADS(+ sizeof(pthread_t))));
		phvi->asl = asl;
		phvi->ew = ew;
		phvi->W = W = ew->w;
		PTHREADS(pthread_mutex_init(&phvi->mutex, 0);)
		phvi->thpv1max = m;
		tp1 = phvi->tpv1 = (Thparshv2*)(phvi + 1);
		for(j = 0; j < m; j++) {
			tp1->tp = phvi;
			tp1->tno = j;
			tp1->ew = 0;
			tp1->u = 0;
			tp1++;
			}
		PTHREADS(phvi->T = (pthread_t*)tp1;)
		phvi->tpv1->ew = ew;
		hvi_ranges(asl, phvi);
		if (!asl->P.krnmax)
			asl->P.krnmax = htcl(asl->P.rnmax*sizeof(Umultinfo)
						+ n_var*sizeof(int));
 have_phvi:
		/* this call's arguments, also when the block is reused */
		phvi->nobj = nobj;
		phvi->ow = ow;
		phvi->y = y;
		PTHREADS(T = phvi->T;)
		phvi->next = 0;
		phvi->m = m;
		tp1 = phvi->tpv1;
		hvi_helpers(asl, ew, tp1, m);
		/* Ranges are handed out in chunks by hvitodo, under omp */
		/* critical or the mutex: each thread takes a chunk and asks for */
		/* the next when it is done (tstart4); maxit = 1 + the highest */
		/* thread number that got work.  pthreads: helpers are started */
		/* only while ranges remain; the caller works as thread 0. */
#ifdef ALLOW_OPENMP
#pragma omp parallel num_threads(m)
 {
		int it, jt;
		Thparshv2 *tpi;

		it = omp_get_thread_num();
		tpi = tp1 + it;
#pragma omp critical
 {
		if ((jt = hvitodo(phvi,tpi)) && maxit <= it)
			maxit = it + 1;
 }
		if (jt)
			tstart4(tpi);
 }
#else
		{
		/* A thread that cannot be started has already been given a */
		/* chunk: the caller does it (tstart4 then takes more), and */
		/* only the threads started, 1, ..., it-1, are joined. */
		Thparshv2 *tpf = 0;

		pthread_mutex_lock(&phvi->mutex);
		for(it = 1; it < m; ++it) {
			tpi = tp1 + it;
			if (!hvitodo(phvi,tpi))
				break;
			if ((j = pthread_create(&T[it], 0, &tstart4, tpi))) {
				fprintf(Stderr, "hvpinit_nc_ASL:  return %d from pthread_create.\n", j);
				tpf = tpi;
				break;
				}
			}
		maxit = it;
		j = hvitodo(phvi,tp1);
		pthread_mutex_unlock(&phvi->mutex);
		if (tpf)
			tstart4(tpf);
		if (j)
			tstart4(tp1);
		}
		while(it > 1) {
			if ((j = pthread_join(T[--it], &rc)))
				fprintf(Stderr,
					"hvpinit_nc_ASL: return %d from pthread_join for thread %d\n",
					j, it);
			}
#endif
		asl->P.thusedhv = maxit;
		tp1 = phvi->tpv1;
		for(tp1e = tp1 + m; tp1 < tp1e; ++tp1) {
			if ((u = tp1->u)) {
				del_mblk(u);
				tp1->u = 0;
				}
			}
		/* hvitodo gave the threads every range with a stored */
		/* Hessian (more than ndhmax may ask for): they are current */
		/* up to the last such group (ihc = 0 would leave them all */
		/* out of date for hvcomp). */
		for(; ihi && ihi->r && ihi->r->hest; ihi = ihi->next)
			ihc = ihi->ihd;
		goto done;
		}
#endif
	s = w + asl->P.dOscratch;
	u = 0;
	/* Groups in increasing ihd.  The last group of the list has */
	/* ihd = ihd_limit + 1 > ndhmax (ndhmax <= ihdmax <= ihd_limit), */
	/* which ends this loop before ranges without stored Hessians. */
	for(ihc = 0; ihi->ihd <= ndhmax; ihi = ihi->next) {
		ihc = ihi->ihd;
		for(r = ihi->r; r; r = r->rlist.prev) {
			for(ui = r->ui, uie = ui + r->nv; ui < uie; ++ui) {
				v = V + *ui;
				v->aO = v->dO = v->adO = 0.;
				}
			h = w + r->hest;
			if ((n1 = r->n) < r->nv) {
				si = s;
				lape = lap = r->lap;
				for(i = 0; i < n1; i++) {
					*si = 1.;
					la = *lape++;
					oc = la->oc;
					ov = la->ov;
					for(ove = ov + la->nnz; ov < ove; ++ov) {
						v = V + *ov;
						v->dO = *oc++;
						v->aO = v->adO = 0.;
						}
					pshv_prod_ASL(ew, r, nobj, ow, y);
					for(ov = la->ov; ov < ove; ++ov)
						V[*ov].dO = 0.;
					*si++ = 0;
					lap1 = lap;
					do *h++ = V[(*lap1++)->u.v].aO;
					   while(lap1 < lape);
					}
				}
			else {
				if (!u) {
					if (!(i = asl->P.krnmax))
						asl->P.krnmax = i =
							htcl(asl->P.rnmax*sizeof(Umultinfo)
								+ n_var*sizeof(int));
					u = (Umultinfo*)new_mblk(asl->P.krnmax);
					}
				bigUmult(ew, h, r, nobj, ow, u, y);
				}
			}
		}
	if (u)
		del_mblk(u);
 done:
	ew->ihdcur = ihc;
	}

 void
hvpinit_ew_ASL(EvalWorkspace *ew, int ndhmax, int nobj, const real *ow, const real *y)
{
	ASL_pfgh *asl = (ASL_pfgh*)ew->asl;
	ASL_CHECK(((ASL*)asl), ASL_read_pfgh, "hvpinit");
	xpsg_check_ASL(ew, nobj, ow, y);
	hvpinit_nc_ASL(ew, ndhmax, nobj, ow, y);
	}

/* Variant of hvpinit_ew() that has a final nerror argument, working
   similarly to the final nerror argument to objval_(), etc. */

 void
hvpinite_ew_ASL(EvalWorkspace *ew, int ndhmax, int nobj, const real *ow, const real *y, fint *nerror)
{
	ASL_pfgh *asl;
	Jmp_buf **Jp, *Jsave, b;
	int xk;

	asl = (ASL_pfgh*)ew->asl;
	ASL_CHECK(((ASL*)asl), ASL_read_pfgh, "hvpinite");
	/* hvpinit_ew_ASL evaluates the functions at x first if necessary */
	if (!nerror) {	/* as without nerror: an error ends the run */
		hvpinit_ew_ASL(ew, ndhmax, nobj, ow, y);
		return;
		}
	Jp = *nerror >= 0 ? &ew->err_jmpw : &ew->err_jmpw1;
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
		hvpinit_ew_ASL(ew, ndhmax, nobj, ow, y);
	*Jp = Jsave;
	}

#ifdef __cplusplus
}
#endif

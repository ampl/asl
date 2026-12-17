/* fixedcompare stub reader [modes]
 * fixedcompare stub reader reduce reference
 *
 * The fixed-variable mask of solvers2 (setfixedmask, specifications.md
 * section 2.9) against the same library without a mask, on any fixture.
 *   reader: fg | pfgh
 *   modes: letters, any combination (default none):
 *     s  varscale with factors 2 and 0.5 on alternate variables;
 *     z  ihd_limit 0 (pfgh): no Hessian is kept between products;
 *     t  hesvecth 4 (pfgh): helper threads for hvcomp (asl2-mt);
 *     i  (with t) sph_opts 256: helper threads for hvinit too;
 *     r  read with ASL_obj_replace_ineq (objective replacement);
 *     w  read with ASL_rowwise_jac;
 *     c  read with ASL_cc_simplify (complementarity conditions);
 *     e  every call in a workspace from ewalloc, not the default one;
 *     d  (pfgh) first derivatives only: the mask is still compiled from
 *        the Hessian's instructions, for the fixtures whose Hessian
 *        fails without a mask.
 * At the start point (0 for a variable without one) and at a perturbed
 * point, both moved inside the bounds, every mask in turn: all
 * variables fixed, then 16 pseudo-random sets, each with flags 0 and
 * ASL_fixed_zero.  Each time the calls below run without a mask, then
 * with it, at the same point; the free entries of the two must agree
 * bit for bit:
 *   objval and objgrd of every objective, conval, jacval, and congrd
 *   in its three congrd_mode forms;
 *   pfgh: for objective 0 (none: nobj = -1) and constraint weights
 *   1, 2, ..: fullhes, duthes, sphes, and hvinit then hvcomp with a
 *   direction that is not zero on the fixed variables, against the
 *   product without a mask whose direction has zeros there; hvcompd
 *   and hvcomps (a capacity of n_var) for objective 0 and for every
 *   constraint.
 * A call that reports an error without the mask, or an entry that is
 * not finite there, is not compared: the mask may remove the error.
 * A call that succeeds without the mask must succeed with it.  With
 * ASL_fixed_zero every fixed entry of a successful call must be +0.
 * Entries the routines must not write (beyond the n by n block of
 * fullhes and duthes, where n = max(c_vars, o_vars), and the positions
 * of other rows in congrd mode 2) are filled beforehand and must keep
 * that value.  Free entries are those of free variables only; a
 * Hessian entry is free when its row and its column are.
 *
 * "reduce": stub has a first variable q at 0, reference is the model
 * AMPL wrote after "fix q := 0" (fixed/models/compare.mod).  With q
 * masked the free values, gradient, Jacobian and (pfgh) Hessian of stub
 * must agree with those of reference to 1e-11 (1 + |reference|).
 *
 * The imported functions of feat/func are linked (svc/funcs.h), and
 * logical constraints are accepted (ASL_allow_CLP).
 * Exit status: 0 = agreement; 3 = a difference; 4 = nothing compared:
 * the reader rejected the file, there are no variables, or every call
 * had an error (ctest SKIP_RETURN_CODE); 2 = usage error.
 */
#include <math.h>
#include <setjmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "asl_pfgh.h"
#include "svc/funcs.h"	/* the imported functions and their funcadd */

static ASL *asl;
static EvalWorkspace *E;	/* every call: the default workspace, or (e) another */
static const char *modes = "";
static int pfgh, hessians, nbad, ncompared;
static Jmp_buf evalerr;

/* One output value and the variables it involves (x order): i, j >= 0
 * for a Hessian entry, j = -1 for a vector entry, i = j = -1 for a value
 * that involves no single variable, i = -2 for a guard entry that the
 * routine must leave alone. */
typedef struct { real v; int i, j; } Entry;
/* One call: its error flag and the number of entries that follow. */
typedef struct { const char *name; int err; size_t n; } Call;
typedef struct {
	Entry *e;
	Call *c;
	size_t ne, me, nc, mc;
	} Record;

static void
rec_call(Record *r, const char *name, int err)
{
	if (r->nc == r->mc) {
		r->mc = r->mc ? 2*r->mc : 64;
		r->c = (Call*)Realloc(r->c, r->mc*sizeof(Call));
		}
	r->c[r->nc].name = name;
	r->c[r->nc].err = err;
	r->c[r->nc++].n = 0;
	}

static void
rec(Record *r, real v, int i, int j)
{
	if (r->ne == r->me) {
		r->me = r->me ? 2*r->me : 1024;
		r->e = (Entry*)Realloc(r->e, r->me*sizeof(Entry));
		}
	r->e[r->ne].v = v;
	r->e[r->ne].i = i;
	r->e[r->ne++].j = j;
	r->c[r->nc-1].n++;
	}

static const real Guard = 12345.678;

static void
guard(real *a, size_t n)
{
	while(n--)
		*a++ = Guard;
	}

/* Entries the call must not write. */
static void
guards(Record *r, const real *a, size_t n)
{
	while(n--)
		rec(r, *a++, -2, -1);
	}

/* x index of an internal variable number. */
static int *vmi;
#define XI(k) (vmi ? vmi[k] : (k))

/* The calls that can jump to err_jmp1 run here. */
enum { Hvcomp, Hvcompd, Hvcomps };
static int
product(int kind, real *hv, const real *p, int nobj, real *y, int co,
	varno_t *z, varno_t *rv)
{
	E->err_jmpw1 = &evalerr;
	if (setjmp(evalerr.jb)) {
		E->err_jmpw1 = 0;
		return 1;
		}
	switch(kind) {
	  case Hvcomp:
		/* Whether hvcomp uses stored range Hessians depends on the
		 * products since the last hvinit, which agree to rounding
		 * only: hvinit makes both records start alike. */
		hvinit_ew(E, nobj, 0, y);
		hvcomp_ew(E, hv, (real*)p, nobj, 0, y);
		break;
	  case Hvcompd:
		hvcompd_ew(E, hv, (real*)p, co);
		break;
	  default:
		*rv = hvcomps_ew(E, hv, (real*)p, co, n_var, z);
		}
	E->err_jmpw1 = 0;
	return 0;
	}

/* First derivatives: every routine of fg and pfgh. */
static void
first(Record *r, real *x)
{
	cgrad *cg;
	char *inrow;
	fint err;
	int i, k, mode;
	real *J, *row, t;

	for(k = 0; k < n_obj; ++k) {
		err = 0;
		t = objval_ew(E, k, x, &err);
		rec_call(r, "objval", err != 0);
		rec(r, t, -1, -1);
		row = (real*)Malloc(n_var*sizeof(real));
		err = 0;
		objgrd_ew(E, k, x, row, &err);
		rec_call(r, "objgrd", err != 0);
		for(i = 0; i < n_var; ++i)
			rec(r, row[i], i, -1);
		free(row);
		}
	if (n_con) {
		row = (real*)Malloc(n_con*sizeof(real));
		err = 0;
		conval_ew(E, x, row, &err);
		rec_call(r, "conval", err != 0);
		for(i = 0; i < n_con; ++i)
			rec(r, row[i], -1, -1);
		free(row);
		}
	if (!nzc)
		return;
	J = (real*)Malloc(nzc*sizeof(real));
	err = 0;
	jacval_ew(E, x, J, &err);
	rec_call(r, "jacval", err != 0);
	for(i = 0; i < n_con; ++i)
		for(cg = Cgrad[i]; cg; cg = cg->next)
			rec(r, J[cg->goff], XI(cg->varno), -1);
	free(J);
	k = n_var > nzc ? n_var : nzc;
	row = (real*)Malloc(k*sizeof(real));
	inrow = (char*)Malloc(nzc);
	for(i = 0; i < n_con; ++i)
		for(mode = 0; mode < 3; ++mode) {
			for(k = 0; k < (mode == 2 ? nzc : n_var); ++k)
				row[k] = Guard;
			asl->i.congrd_mode = mode;
			err = 0;
			congrd_ew(E, i, x, row, &err);
			asl->i.congrd_mode = 0;
			rec_call(r, "congrd", err != 0);
			if (!mode) {
				for(k = 0; k < n_var; ++k)
					rec(r, row[k], k, -1);
				continue;
				}
			if (mode == 1) {
				for(k = 0, cg = Cgrad[i]; cg; cg = cg->next)
					rec(r, row[k++], XI(cg->varno), -1);
				continue;
				}
			/* positions of other rows: left alone */
			memset(inrow, 0, nzc);
			for(cg = Cgrad[i]; cg; cg = cg->next) {
				inrow[cg->goff] = 1;
				rec(r, row[cg->goff], XI(cg->varno), -1);
				}
			for(k = 0; k < nzc; ++k)
				if (!inrow[k])
					rec(r, row[k], -2, -1);
			}
	free(inrow);
	free(row);
	}

/* Hessians (pfgh) at the last x.  p: the direction for products. */
static void
second(Record *r, const real *p)
{
	SputInfo *spi;
	fint err, nh;
	int co, i, j, n, nobj;
	real *H, *y;
	varno_t k, rv, *z;

	nobj = n_obj ? 0 : -1;
	y = 0;	/* no constraints: sphes must match sphsetup's y = 0 */
	if (n_con) {
		y = (real*)Malloc(n_con*sizeof(real));
		for(i = 0; i < n_con; ++i)
			y[i] = i + 1.;
		}
	n = c_vars >= o_vars ? c_vars : o_vars;
	/* Products: n_var entries, then n_var guards. */
	k = (varno_t)n_var*n_var;
	H = (real*)Malloc((k > 2*n_var ? k : 2*n_var)*sizeof(real));

	for(k = 0; k < (varno_t)n_var*n_var; ++k)
		H[k] = Guard;
	err = 0;
	fullhese_ew(E, H, n_var, nobj, 0, y, &err);
	rec_call(r, "fullhes", err != 0);
	for(i = 0; i < n_var; ++i)
		for(j = 0; j < n_var; ++j)
			if (i < n && j < n)
				rec(r, H[(size_t)i*n_var + j], i, j);
			else
				rec(r, H[(size_t)i*n_var + j], -2, -1);

	k = (varno_t)n_var*(n_var + 1)/2;
	for(i = 0; i < k; ++i)
		H[i] = Guard;
	err = 0;
	duthese_ew(E, H, nobj, 0, y, &err);
	rec_call(r, "duthes", err != 0);
	for(j = 0; j < n_var; ++j)
		for(i = 0; i <= j; ++i)
			if (j < n)
				rec(r, H[(size_t)j*(j+1)/2 + i], i, j);
			else
				rec(r, H[(size_t)j*(j+1)/2 + i], -2, -1);

	if ((nh = sphsetup_ew(E, nobj, 0, n_con > 0, 1)) > 0) {
		spi = E->Sputinfo;
		err = 0;
		sphese_ew(E, H, nobj, 0, y, &err);
		rec_call(r, "sphes", err != 0);
		for(j = 0; j < n_var; ++j)
			for(k = spi->hcolstarts[j]; k < spi->hcolstarts[j+1]; ++k)
				rec(r, H[k], spi->hrownos[k], j);
		}

	z = (varno_t*)Malloc(n_var*sizeof(varno_t));
	guard(H, 2*n_var);
	i = product(Hvcomp, H, p, nobj, y, 0, 0, 0);
	rec_call(r, "hvcomp", i);
	for(i = 0; i < n_var; ++i)
		rec(r, H[i], i, -1);
	guards(r, H + n_var, n_var);
	for(co = n_obj ? -1 : 0; co < n_con; ++co) {
		guard(H, 2*n_var);
		i = product(Hvcompd, H, p, 0, 0, co, 0, 0);
		rec_call(r, "hvcompd", i);
		for(i = 0; i < n_var; ++i)
			rec(r, H[i], i, -1);
		guards(r, H + n_var, n_var);
		rv = 0;
		guard(H, 2*n_var);
		i = product(Hvcomps, H, p, 0, 0, co, z, &rv);
		rec_call(r, "hvcomps", i);
		rec(r, (real)rv, -1, -1);
		for(k = 0; k < rv && k < n_var; ++k)
			rec(r, H[k], (int)z[k], -1);
		guards(r, H + n_var, n_var);
		}
	free(z);
	free(H);
	if (y)
		free(y);
	}

static int
same_bits(real a, real b)
{
	return !memcmp(&a, &b, sizeof(real));
	}

/* Compare the record without the mask (R) with the one with it (M). */
static void
compare(const Record *R, const Record *M, const unsigned char *fixed,
	int zero, const char *where)
{
	const Call *cr, *cm, *ce;
	const Entry *er, *em, *ee;
	int fx;
	real a, b;

	if (R->nc != M->nc) {
		printf("%s: %d calls without the mask, %d with it\n",
			where, (int)R->nc, (int)M->nc);
		nbad++;
		return;
		}
	for(cr = R->c, cm = M->c, ce = cr + R->nc; cr < ce; ++cr, ++cm)
		if (cr->n != cm->n && !cr->err && !cm->err) {
			printf("%s: call %d (%s): %d entries without the mask, %d with it\n",
				where, (int)(cr - R->c), cr->name, (int)cr->n,
				(int)cm->n);
			nbad++;
			return;
			}
	er = R->e;
	em = M->e;
	for(cr = R->c, cm = M->c, ce = cr + R->nc; cr < ce; ++cr, ++cm) {
		ee = er + cr->n;
		if (cr->err) {	/* nothing to compare */
			er = ee;
			em += cm->n;
			continue;
			}
		if (cm->err) {
			printf("%s: %s reports an error only with the mask\n",
				where, cr->name);
			nbad++;
			er = ee;
			em += cm->n;
			continue;
			}
		for(; er < ee; ++er, ++em) {
			a = er->v;
			b = em->v;
			if (er->i == -2) {
				if (!same_bits(a, b)) {
					printf("%s: %s wrote outside its result\n",
						where, cr->name);
					nbad++;
					}
				continue;
				}
			fx = (er->i >= 0 && fixed[er->i])
			  || (er->j >= 0 && fixed[er->j]);
			if (fx) {
				if (zero && !same_bits(b, 0.)) {
					/* ASL's printf shows -0 as 0 */
					if (b == 0.)
						printf("%s: %s entry (%d,%d) = -0, not +0\n",
							where, cr->name, er->i, er->j);
					else
						printf("%s: %s entry (%d,%d) = %.17g, not +0\n",
							where, cr->name, er->i, er->j, b);
					nbad++;
					}
				continue;
				}
			if (!isfinite(a))
				continue;
			ncompared++;
			if (!same_bits(a, b)) {
				printf("%s: %s entry (%d,%d): %.17g without the mask, %.17g with it\n",
					where, cr->name, er->i, er->j, a, b);
				nbad++;
				}
			}
		}
	}

/* A point strictly inside the bounds. */
static void
inside(real *x)
{
	int i;
	real L, U, d;

	for(i = 0; i < n_var; ++i) {
		if (Uvx) {
			L = LUv[i];
			U = Uvx[i];
			}
		else {
			L = LUv[2*i];
			U = LUv[2*i+1];
			}
		if (L >= U)
			continue;
		d = U - L < 1. ? 0.25*(U - L) : 0.25;
		if (x[i] <= L)
			x[i] = L + d;
		if (x[i] >= U)
			x[i] = U - d;
		}
	}

static int
run_point(real *x, real *p)
{
	Record R, M;
	real *pf;
	unsigned char *fixed;
	unsigned int state = 1234567;
	int flags, i, k;
	char where[64];

	fixed = (unsigned char*)Malloc(n_var);
	pf = (real*)Malloc(n_var*sizeof(real));
	memset(&R, 0, sizeof(R));
	memset(&M, 0, sizeof(M));
	for(k = 0; k < 17; ++k) {
		for(i = 0; i < n_var; ++i) {
			state = state * 1664525u + 1013904223u;
			fixed[i] = k == 0 ? 1 : (state >> 31) & 1;
			pf[i] = fixed[i] ? 0. : p[i];
			}
		for(flags = 0; flags <= ASL_fixed_zero; flags += ASL_fixed_zero) {
			sprintf(where, "mask %d flags %d", k, flags);
			R.ne = R.nc = M.ne = M.nc = 0;
			setfixedmask_ew(E, NULL, 0);
			first(&R, x);
			if (hessians)
				second(&R, pf);
			setfixedmask_ew(E, fixed, flags);
			first(&M, x);
			if (hessians)
				second(&M, p);
			compare(&R, &M, fixed, flags, where);
			}
		}
	setfixedmask_ew(E, NULL, 0);
	free(R.e);
	free(R.c);
	free(M.e);
	free(M.c);
	free(pf);
	free(fixed);
	return 0;
	}

static int
run(const char *stub)
{
	FILE *nl;
	fint err = 0;
	int flags, i;
	real *p, *x;

	asl = ASL_alloc(pfgh ? ASL_read_pfgh : ASL_read_fg);
	if (!(nl = jac0dim(stub, (fint)strlen(stub))))
		return 4;
	want_xpi0 = 1;
	if (strchr(modes, 'z'))
		ihd_limit = 0;
	/* logical constraints have no derivatives: accept them, as
	 * derivcheck does */
	flags = ASL_return_read_err | ASL_allow_CLP;
	if (strchr(modes, 'r'))
		flags |= ASL_obj_replace_ineq;
	if (strchr(modes, 'w'))
		flags |= ASL_rowwise_jac;
	if (strchr(modes, 'c'))
		flags |= ASL_cc_simplify;
	if ((pfgh ? pfgh_read(nl, flags) : fg_read(nl, flags)) || n_var <= 0)
		return 4;
	if (strchr(modes, 't'))
		((ASL_pfgh*)asl)->P.hesvecth = 4;
	if (strchr(modes, 'i'))
		((ASL_pfgh*)asl)->P.sph_opts |= 256;
	if (strchr(modes, 's'))
		for(i = 0; i < n_var; ++i) {
			varscale(i, i & 1 ? 0.5 : 2., &err);
			if (err)
				return 2;
			}
	vmi = asl->i.vmap ? get_vminv_ASL(asl) : 0;
	E = strchr(modes, 'e') ? ewalloc() : asl->i.Ew0;
	x = (real*)Malloc(n_var*sizeof(real));
	p = (real*)Malloc(n_var*sizeof(real));
	for(i = 0; i < n_var; ++i) {
		x[i] = X0 ? X0[i] : 0.;
		p[i] = 1. + 0.25*(i % 5);
		}
	inside(x);
	run_point(x, p);
	for(i = 0; i < n_var; ++i)
		x[i] += 0.0625*(1. + fabs(x[i]))*((i % 3) - 1.);
	inside(x);
	run_point(x, p);
	free(p);
	free(x);
	ASL_free(&asl);
	return 0;
	}

/* "reduce": dense results of the small models in fixed/. */
enum { N = 8 };
typedef struct { real f, c[N], g[N], j[N][N], h[N][N]; } Dense;

static ASL *
load(const char *stub)
{
	FILE *nl;

	asl = ASL_alloc(pfgh ? ASL_read_pfgh : ASL_read_fg);
	if (!(nl = jac0dim(stub, (fint)strlen(stub))))
		return 0;
	want_xpi0 = 1;
	if ((pfgh ? pfgh_read(nl, ASL_return_read_err)
		  : fg_read(nl, ASL_return_read_err))
	 || !X0 || n_var > N || n_con > N)
		return 0;
	return asl;
	}

static int
dense(Dense *d)
{
	cgrad *cg;
	fint err = 0;
	int i;
	real J[N*N], y[N];

	memset(d, 0, sizeof(*d));
	d->f = objval(0, X0, &err);
	conval(X0, d->c, &err);
	objgrd(0, X0, d->g, &err);
	jacval(X0, J, &err);
	if (err)
		return 1;
	for(i = 0; i < n_con; ++i) {
		y[i] = i + 1.;
		for(cg = Cgrad[i]; cg; cg = cg->next)
			d->j[i][cg->varno] = J[cg->goff];
		}
	if (pfgh)
		fullhese(&d->h[0][0], N, 0, 0, y, &err);
	return err != 0;
	}

static int
near(real a, real b)
{
	return fabs(a - b) <= 1e-11*(1. + fabs(b));
	}

static int
reduce(const char *stub, const char *reference)
{
	Dense ref, d;
	unsigned char fixed[N] = {1};
	int flags, i, j;

	if (!load(reference) || n_var != 2 || dense(&ref))
		return 2;
	ASL_free(&asl);
	if (!load(stub) || n_var != 3 || X0[0] != 0.)
		return 2;
	for(flags = 0; flags <= ASL_fixed_zero; flags += ASL_fixed_zero) {
		setfixedmask(fixed, flags);
		if (dense(&d)) {
			printf("reduce: an error with q masked\n");
			return 3;
			}
		nbad += !near(d.f, ref.f);
		for(i = 0; i < n_con; ++i)
			nbad += !near(d.c[i], ref.c[i]);
		for(i = 1; i < n_var; ++i) {
			nbad += !near(d.g[i], ref.g[i-1]);
			for(j = 0; j < n_con; ++j)
				nbad += !near(d.j[j][i], ref.j[j][i-1]);
			for(j = 1; j < n_var; ++j)
				nbad += !near(d.h[i][j], ref.h[i-1][j-1]);
			}
		if (flags) {
			nbad += !same_bits(d.g[0], 0.);
			for(j = 0; j < n_var; ++j)
				nbad += !same_bits(d.h[0][j], 0.)
					+ !same_bits(d.h[j][0], 0.);
			}
		ncompared++;
		}
	/* Without the mask the derivative in q is singular at q = 0. */
	setfixedmask(NULL, 0);
	{
		fint err = 0;
		objgrd(0, X0, d.g, &err);
		if (!err && isfinite(d.g[0])) {
			printf("reduce: no singularity without the mask\n");
			nbad++;
			}
	}
	ASL_free(&asl);
	return 0;
	}

int
main(int argc, char **argv)
{
	int rc;

	if (argc < 3 || argc > 5
	 || (strcmp(argv[2], "fg") && strcmp(argv[2], "pfgh"))) {
		fprintf(stderr, "usage: fixedcompare stub fg|pfgh [modes]\n"
			"       fixedcompare stub fg|pfgh reduce reference\n");
		return 2;
		}
	pfgh = !strcmp(argv[2], "pfgh");
	if (argc > 3 && !strcmp(argv[3], "reduce")) {
		if (argc != 5)
			return 2;
		rc = reduce(argv[1], argv[4]);
		}
	else {
		if (argc > 3)
			modes = argv[3];
		if (!pfgh && strpbrk(modes, "ztid"))
			return 2;
		hessians = pfgh && !strchr(modes, 'd');
		rc = run(argv[1]);
		}
	if (rc)
		return rc;
	printf("fixedcompare %s %s: %d entries compared, %d differences\n",
		argv[2], argc > 3 ? argv[3] : "", ncompared, nbad);
	if (nbad)
		return 3;
	return ncompared ? 0 : 4;
	}

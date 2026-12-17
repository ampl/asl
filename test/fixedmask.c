/* ASL2 fg and pfgh. Exercise fixed operands with normal reader settings. */
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "asl_pfgh.h"
#include "fixedmask.h"
#include "opno2.h"

#define CHECK(e) do { if (!(e)) { \
	fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #e); \
	return 1; } } while(0)

static int near_value(real a, real b)
{
	return fabs(a - b) <= 1e-11*(1. + fabs(b));
	}

/* An active base must still signal the singularity even if a
 * derivative happens to vanish at this point. */
static int singular(ASL *asl, EvalWorkspace *ew, int obj, real *y, int var)
{
	real h[16];
	fint err = 0;

	fullhese_ew(ew, h, n_var, obj, 0, y, &err);
#ifdef WANT_INFNAN
	return !err && !isfinite(h[var*(n_var+1)]);
#else
	(void)var;
	return err != 0;
#endif
	}

/* No powers. f = sin(q)*exp(x), c = sin(exp(sin(q)+cos(x))).
 * Check the product, both inputs and a group with two unary results
 * before any numerical evaluation. */
static int activity(ASL *asl)
{
	ASL_pfgh *pf = (ASL_pfgh*)asl;
	EvalWorkspace *ew = asl->i.Ew0;
	unsigned char mask[3] = {0, 0, 1};
	psb_elem *b = pf->P.ops->pi.b;
	psg_elem *g = pf->P.cps->g;
	int *op, i, j, both;

	CHECK(b && b+1 == pf->P.ops->pi.be);
	op = b->o.b;
	CHECK(op && *op == OPMULT2);
	CHECK(g && g+1 == pf->P.cps->ge && g->nu == 2);
	for(i = 0; i < 8; ++i) {
		mask[0] = i & 1;
		mask[1] = (i >> 1) & 1;
		both = mask[0] && mask[1];
		setfixedmask(mask, 0);
		CHECK(inactive_ew_ASL(ew, op[3]) == mask[0]);
		CHECK(inactive_ew_ASL(ew, op[4]) == mask[1]);
		CHECK(inactive_ew_ASL(ew, op[2]) == both);
		CHECK(inactive_ew_ASL(ew, g->gm) == both);
		for(j = 0; j < g->nu; ++j)
			CHECK(inactive_ew_ASL(ew, g->g.i[j]) == both);
		}
	setfixedmask(NULL, 0);
	CHECK(!inactive_ew_ASL(ew, op[2]));
	return 0;
	}

/* f = if z > 0 then sin(q)^p else sin(x)^p. The two sin results
 * share a temporary. Either free operand must keep it active, even
 * when the last definition belongs to the fixed branch. */
static int aliases(ASL *asl)
{
	EvalWorkspace *ew = asl->i.Ew0;
	unsigned char mask[3] = {0};
	real x[3] = {0., 0., 1.}, h[9], y = 1.;
	fint err = 0;
	int i;

	for(i = 0; i < 2; ++i) {
		xunknown();
		x[2] = i ? -1. : 1.;
		mask[i] = 0;
		mask[1-i] = 1;
		setfixedmask(mask, 0);
		xknowne(x, &err);
		CHECK(!err && singular(asl, ew, 0, 0, i));
		CHECK(singular(asl, ew, -1, &y, i));
		mask[i] = 1;
		setfixedmask(mask, 0);
		fullhese(h, 3, 0, 0, &y, &err);
		CHECK(!err && near_value(h[0], 0.) && near_value(h[4], 0.));
		}
	return 0;
	}

/* f = if z > 0 then q^p else x^p, c = (if z > 0 then q else x)^p.
 * The branches have different input slots even if their results share
 * a temporary. The outer power sees both possible arguments. */
static int conditional(ASL *asl)
{
	EvalWorkspace *ew = asl->i.Ew0;
	unsigned char mask[3] = {1, 0, 0};
	real x[3] = {0., 0., 1.}, h[9], y = 1.;
	fint err = 0;

	setfixedmask(mask, 0);
	xknowne(x, &err);
	CHECK(!err);
	fullhese(h, 3, 0, 0, 0, &err);
	CHECK(!err && near_value(h[0], 0.) && near_value(h[4], 0.));
	CHECK(singular(asl, ew, -1, &y, 0));
#ifdef WANT_INFNAN
	setfixedmask(mask, ASL_fixed_zero);
	fullhese(h, 3, -1, 0, &y, &err);
	CHECK(!err && h[0] == 0. && !signbit(h[0]));
	setfixedmask(mask, 0);
#endif

	/* Switch branches without changing the mask. */
	xunknown();
	x[2] = -1.;
	xknowne(x, &err);
	CHECK(!err && singular(asl, ew, 0, 0, 1));
	CHECK(singular(asl, ew, -1, &y, 1));
	mask[1] = 1;
	setfixedmask(mask, 0);
	fullhese(h, 3, 0, 0, &y, &err);
	CHECK(!err && near_value(h[4], 0.));
	return 0;
	}

/* Repeating the fixed set preserves even a pending derivative error.
 * The next evaluation at x must find the same point in the cache. */
static int repeat_mask(ASL *asl, EvalWorkspace *ew, real *x, const unsigned char *mask)
{
	unsigned char copy[4] = {0};
	struct FixedMask *program = ew->fixedmask;
	DerivErrInfo *errors = ew->Derrs;
	size_t nx = ew->nxval;
	int hd = ew->ihdcur, i, kind;
	fint err = 0;

	CHECK(n_var <= 4 && !xknowne_ew(ew, x, &err) && !err);
	kind = ew->x0kind;
	CHECK(kind & ASL_x_known);
	setfixedmask_ew(ew, mask, 0);
	if (mask)
		memcpy(copy, mask, n_var);
	setfixedmask_ew(ew, copy, 0);
	for(i = 0; i < n_var; ++i)
		if (copy[i])
			copy[i] = 255;
	setfixedmask_ew(ew, copy, ASL_fixed_zero);
	setfixedmask_ew(ew, copy, 0);
	setfixedmask_ew(ew, copy, 0);
	CHECK(ew->fixedmask == program && ew->Derrs == errors);
	CHECK(ew->x0kind == kind && ew->ihdcur == hd);
	CHECK(!xknowne_ew(ew, x, &err) && !err && ew->nxval == nx);
	return 0;
	}

/* Both extrema select the first operand at the tie. Their static support
 * still includes each of the other operands, independently of the first
 * mask. Exercise replay in both directions, including resets. */
static int extrema(ASL *asl)
{
	EvalWorkspace *ew = asl->i.Ew0;
	struct FixedMask *program;
	unsigned char mask[3] = {0};
	real x[3] = {0}, h[9], y = 1.;
	int i;
	fint err = 0;

	setfixedmask(NULL, 0);
	setfixedmask(mask, 0);
	CHECK(!ew->fixedmask);
	xknowne(x, &err);
	CHECK(!err);
	CHECK(!repeat_mask(asl, ew, x, NULL));
	memset(mask, 1, sizeof(mask));
	setfixedmask(mask, 0);
	program = ew->fixedmask;
	CHECK(program);
	for(i = 2; i >= 0; --i) {
		fullhese(h, 3, 0, 0, &y, &err);
		CHECK(!err && near_value(h[0], 0.));
		mask[i] = 0;
		setfixedmask(mask, 0);
		CHECK(singular(asl, ew, 0, 0, 0));
		CHECK(singular(asl, ew, -1, &y, 0));
		mask[i] = 255;
		setfixedmask(mask, 0);
		CHECK(ew->fixedmask == program);
		}
	memset(mask, 0, sizeof(mask));
	setfixedmask(mask, 0);
	CHECK(singular(asl, ew, 0, &y, 0));
	CHECK(!repeat_mask(asl, ew, x, NULL));
	CHECK(singular(asl, ew, 0, &y, 0));
	memset(mask, 1, sizeof(mask));
	setfixedmask(mask, 0);
	CHECK(ew->fixedmask == program);
	fullhese(h, 3, 0, 0, &y, &err);
	CHECK(!err && near_value(h[0], 0.));
	return 0;
	}

/* At q = r = 0 the objective multiplies the six elementary values
 * by x. The constraint evaluates them as six groups on q^2 + r^2
 * or shifts of it, with the opposite endpoints for asin and acos. */
static int endpoints(ASL *asl)
{
	ASL_pfgh *pf = (ASL_pfgh*)asl;
	unsigned char mask[3] = {1, 0, 1};
	real x[3] = {0., 2., 0.}, g[3], j[3], h[9], c, f, y = 1.;
	real halfpi = asin(1.);
	fint err = 0;

	if (asl->i.ASLtype == ASL_read_pfgh)
		CHECK(!pf->P.nobjgroups && pf->P.ncongroups == 6);
	setfixedmask(mask, 0);
	f = objval(0, x, &err);
	CHECK(!err && near_value(f, 4. + 6.*halfpi));
	conval(x, &c, &err);
	CHECK(!err && near_value(c, 4. - halfpi));
	objgrd(0, x, g, &err);
	CHECK(!err && near_value(g[1], 4. + 3.*halfpi));
	jacval(x, j, &err);
	CHECK(!err && near_value(j[1], 4.));
	if (asl->i.ASLtype == ASL_read_pfgh) {
		fullhese(h, 3, 0, 0, &y, &err);
		CHECK(!err && near_value(h[4], 4.) && isfinite(h[0]));
		}
	CHECK(isfinite(g[0]) && isfinite(j[0]));

	/* A free r keeps the group inputs active even though 2*r = 0.
	 * The objective still has only q in its singular operands. */
	mask[2] = 0;
	setfixedmask(mask, 0);
	objgrd(0, x, g, &err);
	CHECK(!err && near_value(g[1], 4. + 3.*halfpi));
	jacval(x, j, &err);
	CHECK(err);
	mask[2] = 1;
	setfixedmask(mask, 0);
	congrd(0, x, j, &err);
	CHECK(!err && near_value(j[1], 4.));
	return 0;
	}

/* At q = r = 0, f = x*x + x*y and c = x*x + y*y. */
static int check_free(ASL *asl, EvalWorkspace *ew, real *x)
{
	real f, c, g[4], j[4], h[16], H[16] = {0}, y = 1.;
	real p[4] = {0., 2., -1., 0.}, hv[4], v[4] = {0};
	varno_t z[4], nz;
	SputInfo *si;
	int i, k, n = n_var;
	fint err = 0;

	f = objval_ew(ew, 0, x, &err);
	CHECK(!err && near_value(f, 10.));
	conval_ew(ew, x, &c, &err);
	CHECK(!err && near_value(c, 13.));
	objgrd_ew(ew, 0, x, g, &err);
	CHECK(!err && near_value(g[1], 7.) && near_value(g[2], 2.));
	jacval_ew(ew, x, j, &err);
	CHECK(!err && near_value(j[1], 4.) && near_value(j[2], 6.));

	if (asl->i.ASLtype == ASL_read_fg) {
		congrd_ew(ew, 0, x, g, &err);
		CHECK(!err && near_value(g[1], 4.) && near_value(g[2], 6.));
		return 0;
		}

	sphese_ew(ew, h, 0, 0, &y, &err);
	CHECK(!err);
	si = ew->Sputinfo;
	for(i = 0; i < n; ++i)
		for(k = si->hcolstarts[i]; k < si->hcolstarts[i+1]; ++k)
			H[si->hrownos[k] + i*n] = h[k];
	CHECK(near_value(H[1+n], 4.) && near_value(H[1+2*n], 1.)
		&& near_value(H[2+2*n], 2.));
	duthese_ew(ew, h, 0, 0, &y, &err);
	CHECK(!err && near_value(h[2], 4.) && near_value(h[4], 1.)
		&& near_value(h[5], 2.));
	fullhese_ew(ew, h, n, 0, 0, &y, &err);
	CHECK(!err && near_value(h[1+n], 4.) && near_value(h[1+2*n], 1.)
		&& near_value(h[2+n], 1.) && near_value(h[2+2*n], 2.));
	/* A finite coefficient here also checks that the masked opcode
	 * was reached in WANT_INFNAN builds, even for separable powers. */
	CHECK(isfinite(h[0]));
	hvcomp_ew(ew, hv, p, 0, 0, &y);
	CHECK(near_value(hv[1], 7.) && near_value(hv[2], 0.));
	hvinit_ew(ew, 0, 0, &y);
	hvcomp_ew(ew, hv, p, 0, 0, &y);
	CHECK(near_value(hv[1], 7.) && near_value(hv[2], 0.));
	hvcompd_ew(ew, hv, p, -1);
	CHECK(near_value(hv[1], 3.) && near_value(hv[2], 2.));
	nz = hvcomps_ew(ew, hv, p, 0, n, z);
	CHECK(nz <= n);
	for(k = 0; k < nz; ++k)
		v[z[k]] = hv[k];
	CHECK(near_value(v[1], 4.) && near_value(v[2], -2.));
	return 0;
	}

/* At q=4 even the fixed entries are regular and nonzero. Switching
 * output policy must not affect the underlying numerical caches. */
static int projected(ASL *asl)
{
	unsigned char mask[] = {1,0,0};
	real x[] = {4.,2.,3.}, p[] = {0.,1.,0.}, y = 1.;
	real g[3], h[12], raw[9], v[3];
	EvalWorkspace *ew = asl->i.Ew0;
	SputInfo *si;
	varno_t z[3], nz;
	int i, j, k, tri, kind, hd;
	MaskOp *ops;
	unsigned char *activity;
	size_t nx;
	fint err = 0;

	setfixedmask(mask, 0);
	xknowne(x, &err);
	CHECK(!err);
	fullhese(raw, 3, 0, 0, &y, &err);
	CHECK(!err && raw[0] && raw[1]);
	hvinit(0, 0, &y);
	nx = ew->nxval;
	hd = ew->ihdcur;
	kind = ew->x0kind;
	setfixedmask(mask, ASL_fixed_zero);
	CHECK(ew->nxval == nx && ew->ihdcur == hd && ew->x0kind == kind);
	objgrd(0, x, g, &err);
	CHECK(!err && g[0] == 0. && near_value(g[1], 9.));
	jacval(x, g, &err);
	CHECK(!err && g[0] == 0. && near_value(g[1], 4. + pow(4.,1.852)));
	for(i = 0; i < 3; ++i) {
		asl->i.congrd_mode = i;
		g[0] = -1.;
		congrd(0, x, g, &err);
		CHECK(!err && g[0] == 0. && near_value(g[2], 6.));
		}
	asl->i.congrd_mode = 0;
	for(i = 0; i < 12; ++i)
		h[i] = -17.;
	fullhese(h, 4, 0, 0, &y, &err);
	CHECK(!err);
	for(i = k = 0; i < 3; ++i) {
		CHECK(h[4*i + 3] == -17.);
		for(j = 0; j < 3; ++j)
			CHECK(h[4*i+j] == (i && j ? raw[3*i+j] : 0.));
		}
	duthese(h, 0, 0, &y, &err);
	CHECK(!err);
	for(i = 0; i < 3; ++i)
		for(j = 0; j <= i; ++j)
			CHECK(h[k++] == (j ? raw[3*i+j] : 0.));
	for(tri = 0; tri < 3; ++tri) {
		CHECK(sphsetup(0, 0, 1, tri) > 0);
		sphese(h, 0, 0, &y, &err);
		CHECK(!err);
		si = ew->Sputinfo;
		for(i = 0; i < 3; ++i)
			for(k = si->hcolstarts[i] - Fortran; k < si->hcolstarts[i+1] - Fortran; ++k) {
				j = si->hrownos[k] - Fortran;
				CHECK(h[k] == (i && j ? raw[3*i+j] : 0.));
				}
		}
	hvcomp(v, p, 0, 0, &y);
	CHECK(v[0] == 0. && near_value(v[1], 4.) && near_value(v[2], 1.));
	hvcompd(v, p, -1);
	CHECK(v[0] == 0. && near_value(v[1], 2.) && near_value(v[2], 1.));
	nz = hvcomps(v, p, 0, 3, z);
	CHECK(nz == 3 && z[0] == Fortran && v[0] == 0. && near_value(v[1], 2.));
	CHECK(hvcomps(v, p, -1, 3, 0) == 3 && v[0] == 0.);
	setfixedmask(mask, 0);
	fullhese(h, 3, 0, 0, &y, &err);
	CHECK(!err && !memcmp(h, raw, sizeof(raw)));
	ops = ew->fixedmask->ops;
	activity = ew->fixedmask->active;
	setfixedmask(NULL, 0);
	CHECK(ew->fixedmask->ops == ops && !ew->fixedmask->enabled);
	setfixedmask(mask, ASL_fixed_zero);
	CHECK(ew->fixedmask->ops == ops && ew->fixedmask->active == activity);
	fullhese(h, 3, 0, 0, &y, &err);
	CHECK(!err && h[0] == 0. && near_value(h[4], 4.));
	return 0;
	}

/* x^p + (-2)^p, x*(-2)^p. The exponent is an ordinary variable. */
static int negative(ASL *asl, int fg)
{
	unsigned char mask[] = {0,1};
	real x[] = {-2.,3.}, g[2], h[4], p[] = {1.,0.}, f;
	fint err = 0;

	setfixedmask(mask, ASL_fixed_zero);
	f = objval(0, x, &err);
	CHECK(!err && near_value(f, -16.));
	objgrd(0, x, g, &err);
	CHECK(!err && near_value(g[0], 12.) && g[1] == 0.);
	jacval(x, g, &err);
	CHECK(!err && near_value(g[0], -8.) && g[1] == 0.);
	if (!fg) {
		fullhese(h, 2, 0, 0, 0, &err);
		CHECK(!err && near_value(h[0], -12.) && h[1] == 0.);
		hvcomp(g, p, 0, 0, 0);
		CHECK(near_value(g[0], -12.) && g[1] == 0.);
		}
	mask[0] = 1;
	mask[1] = 0;
	setfixedmask(mask, 0);
	objgrd(0, x, g, &err);
	CHECK(err || !isfinite(g[1]));
	mask[1] = 1;
	setfixedmask(mask, ASL_fixed_zero);
	objgrd(0, x, g, &err);
	CHECK(!err && g[0] == 0. && g[1] == 0.);
	x[1] = 2.5;
	f = objval(0, x, &err);
	CHECK(err || !isfinite(f));
	return 0;
	}

static int origin(ASL *asl, int fg)
{
	unsigned char mask[] = {1,1,0};
	real x[] = {0.,0.,2.}, g[3], h[9], y = 1.;
	fint err = 0;
	int i;

	/* Preserve the platform's value behavior at atan2(0,0). */
	setfixedmask(mask, 0);
	objval(0, x, &err);
	if (err) {
		setfixedmask(NULL, 0);
		objval(0, x, &err);
		CHECK(err);
		return 0;
		}
	objgrd(0, x, g, &err);
	CHECK(!err && g[0] == 0. && g[1] == 0. && near_value(g[2], 4.));
	jacval(x, g, &err);
	CHECK(!err && g[0] == 0. && g[1] == 0. && near_value(g[2], 4.));
	if (!fg) {
		fullhese(h, 3, 0, 0, &y, &err);
		CHECK(!err && near_value(h[8], 4.));
		for(i = 0; i < 8; ++i)
			CHECK(h[i] == 0.);
		}
	mask[0] = 0;
	setfixedmask(mask, 0);
	objgrd(0, x, g, &err);
	CHECK(err || !isfinite(g[0]));
	return 0;
	}

/* The cases.  mask fixes q (and r): x = (q, x, y, r) at (0, 2, 3, 0). */
static unsigned char mask[4] = {1, 0, 0, 1}, partial[4] = {0, 0, 1, 1};

/* At zero the inner slope vanishes, but x remains free. */
static int case_nested(ASL *asl, int fg)
{
	real x[4] = {0., 2., 3., 0.};
	fint err = 0;
	unsigned char m[2] = {0, 1};

	(void)fg;
	CHECK(n_var == 2);
	setfixedmask(m, ASL_fixed_zero);
	xknowne(x, &err);
	CHECK(!err && singular(asl, asl->i.Ew0, 0, 0, 0));
	return 0;
	}

static int case_powers(ASL *asl, int fg)
{
	if (n_var == 2)
		CHECK(!negative(asl, fg));
	else
		CHECK(n_var == 3 && !origin(asl, fg));
	return 0;
	}

/* sqrt(if z > 0 then sin(q) else sin(x)) and sqrt(min(q,x)).
 * Both operands contribute even when the first one wins. */
static int case_branchroot(ASL *asl, int fg)
{
	real x[4] = {0., 0., 3., 0.}, g[4], j[4];
	unsigned char m[4];
	fint err = 0;
	int i;

	(void)fg;
	for(i = 0; i < 2; ++i) {
		m[0] = m[1] = 1;
		m[2] = 0;
		m[3] = 1;
		m[i] = 0;
		setfixedmask(m, 0);
		objgrd(0, x, g, &err);
		CHECK(err);
		jacval(x, j, &err);
		CHECK(err);
		}
	m[1] = 1;
	setfixedmask(m, ASL_fixed_zero);
	objgrd(0, x, g, &err);
	CHECK(!err && near_value(g[2], 6.));
	jacval(x, j, &err);
	CHECK(!err && near_value(j[2], 6.));
	return 0;
	}

/* fg: the free gradient and Jacobian of the models that reduce to
 * f = x*x + x*y, c = x*x + y*y at q = 0, in an explicit and the default
 * workspace, and the true derivatives at q = 4. */
static int case_fg(ASL *asl, const char *name)
{
	EvalWorkspace *ew;
	real x[4] = {0., 2., 3., 0.}, g[4], j[4];
	fint err = 0;
	int i;

	CHECK(n_var == 3 || n_var == 4);
	ew = ewalloc();
	setfixedmask_ew(ew, mask, 0);
	CHECK(!check_free(asl, ew, x));
	CHECK(!repeat_mask(asl, ew, x, mask));
	setfixedmask_ew(ew, mask, ASL_fixed_zero);
	CHECK(!check_free(asl, ew, x));
	setfixedmask(mask, ASL_fixed_zero);
	CHECK(!check_free(asl, asl->i.Ew0, x));
	if (!strcmp(name, "rootcommon")) {
		setfixedmask_ew(ew, NULL, 0);
		objgrd_ew(ew, 0, x, g, &err);
		CHECK(err);
		setfixedmask_ew(ew, mask, 0);
		CHECK(!check_free(asl, ew, x));
		}
	xunknown();
	x[0] = 4.;
	objgrd(0, x, g, &err);
	CHECK(!err && g[0] == 0.);
	for(i = 0; i <= 2; ++i) {
		asl->i.congrd_mode = i;
		congrd(0, x, j, &err);
		CHECK(!err && j[0] == 0.);
		}
	jacval(x, j, &err);
	CHECK(!err && j[0] == 0.);
	return 0;
	}

static int case_project(ASL *asl, int fg)
{
	(void)fg;
	CHECK(n_var == 3 && !projected(asl));
	return 0;
	}

/* hes2err1 reduces to f = x*x + x*y + y*y, c = x*x + exp(y).
 * The first Hessian call must use X0, including its nonzero y. */
static int case_first(ASL *asl, int fg)
{
	real h[16], y = 1.;
	fint err = 0;

	(void)fg;
	CHECK(n_var == 3 && n_con == 1 && X0);
	setfixedmask(mask, 0);
	fullhese(h, 3, 0, 0, &y, &err);
	CHECK(!err && near_value(h[4], 4.) && near_value(h[7], 1.)
		&& near_value(h[8], 2. + exp(-0.3)));
	return 0;
	}

/* sqrt(q) + (q - 4)^2 + (x - 2)^2 at (0,1). */
static int case_sqrt(ASL *asl, int fg)
{
	real x[4] = {-1., 2., 3., 0.}, h[16], g[4];
	fint err = 0;

	CHECK(n_var == 2 && X0);
	objgrd(0, X0, g, &err);
	CHECK(err);
	setfixedmask(mask, 0);
	objgrd(0, X0, g, &err);
	CHECK(!err && near_value(g[1], -2.));
	if (!fg) {
		fullhese(h, 2, 0, 0, 0, &err);
		CHECK(!err && near_value(h[3], 2.));
		}
	objval(0, x, &err);
	CHECK(err); /* The value still needs a nonnegative argument. */
	setfixedmask(NULL, 0);
	objgrd(0, X0, g, &err);
	CHECK(err);
	return 0;
	}

/* The models below have 3 or 4 variables, one constraint, one objective. */
static int small(ASL *asl)
{
	return n_var >= 3 && n_var <= 4 && n_con == 1 && n_obj == 1;
	}

/* Only this process sees the invalid derivative instruction. */
static int case_badop(ASL *asl, int fg)
{
	psb_elem *b;

	(void)fg;
	CHECK(small(asl));
	b = ((ASL_pfgh*)asl)->P.ops->pi.b;
	CHECK(b && b->o.f);
	*b->o.f = -1;
	setfixedmask(mask, 0);
	fprintf(stderr, "setfixedmask returned after an unknown opcode\n");
	return 1;
	}

static int case_endpoints(ASL *asl, int fg)
{
	(void)fg;
	CHECK(small(asl) && n_var == 3 && !endpoints(asl));
	return 0;
	}

static int case_activity(ASL *asl, int fg)
{
	(void)fg;
	CHECK(small(asl) && n_var == 3 && !activity(asl));
	return 0;
	}

static int case_aliases(ASL *asl, int fg)
{
	(void)fg;
	CHECK(small(asl) && n_var == 3 && !aliases(asl));
	return 0;
	}

static int case_extrema(ASL *asl, int fg)
{
	(void)fg;
	CHECK(small(asl) && n_var == 3 && !extrema(asl));
	return 0;
	}

static int case_conditional(ASL *asl, int fg)
{
	(void)fg;
	CHECK(small(asl) && n_var == 3 && !conditional(asl));
	return 0;
	}

static int pzero(real a)
{
	real z = 0.;

	return !memcmp(&a, &z, sizeof(real));
	}

/* f = x*signpow(q,1) + x*signpow(q,r) + x^2 at (q,x,r) = (0,2,1): a
 * zero base that depends on fixed variables only, but with R = 1,
 * where the partials are finite (the constant integer and the free
 * exponent forms of fg).  fg takes its shortcut for a fixed zero base
 * only for 0 < R < 1, so the mask changes no gradient entry.  With
 * flags 0 section 2.9 leaves the entry of q unspecified; checking it
 * keeps fg in line with pfgh there.  With ASL_fixed_zero it is +0. */
static int case_unitpower(ASL *asl, int fg)
{
	unsigned char m[3] = {1, 0, 0};
	real x[3] = {0., 2., 1.}, g[3], g0[3];
	fint err = 0;
	int i;

	(void)fg;
	CHECK(n_var == 3 && n_con == 0 && n_obj == 1);
	objgrd(0, x, g0, &err);
	CHECK(!err && near_value(g0[0], 4.) && near_value(g0[1], 4.));
	setfixedmask(m, 0);
	objgrd(0, x, g, &err);
	CHECK(!err);
	for(i = 0; i < 3; ++i)
		CHECK(!memcmp(&g[i], &g0[i], sizeof(real)));
	setfixedmask(m, ASL_fixed_zero);
	objgrd(0, x, g, &err);
	CHECK(!err && pzero(g[0]));
	for(i = 1; i < 3; ++i)
		CHECK(!memcmp(&g[i], &g0[i], sizeof(real)));
	return 0;
	}

/* f = q^1.852 + x*sqrt(q) + x^2 + x*y,
 * c = x*q*abs(q)^0.852 + x^2 + y^2. */
static int case_reduced(ASL *asl, int fg)
{
	EvalWorkspace *other;
	real x[4] = {0., 2., 3., 0.}, p[3] = {0., 1., 0.}, hv[3], g[4], j[4];
	fint err = 0;

	(void)fg;
	CHECK(small(asl) && n_var == 3);
	other = ewalloc();
	CHECK(sphsetup(0, 0, 1, 1) > 0);
	setfixedmask_ew(other, mask, 0);
	CHECK(!check_free(asl, other, x));
	hvcompd_ew(other, hv, p, -1);
	CHECK(near_value(hv[1], 2.) && near_value(hv[2], 1.));
	xunknown_ew(other);
	x[0] = 4.;
	objgrd_ew(other, 0, x, g, &err);
	CHECK(!err && near_value(g[1], 9.) && near_value(g[2], 2.));
	jacval_ew(other, x, j, &err);
	CHECK(!err && near_value(j[1], 4. + pow(4., 1.852)));
	return 0;
	}

/* A shared sqrt(q^2 + r^2) feeds both functions. */
static int case_rootcommon(ASL *asl, int fg)
{
	real x[4] = {0., 2., 3., 0.}, g[4];
	fint err = 0;

	(void)fg;
	CHECK(small(asl) && n_var == 4 && ((ASL_pfgh*)asl)->P.nlhesfun);
	ewalloc();
	CHECK(sphsetup(0, 0, 1, 1) > 0);
	setfixedmask(mask, 0);
	CHECK(!check_free(asl, asl->i.Ew0, x));
	setfixedmask(partial, 0);
	objgrd(0, x, g, &err);
	CHECK(err);
	setfixedmask(mask, 0);
	CHECK(!check_free(asl, asl->i.Ew0, x));
	return 0;
	}

/* pfgh, the models that reduce to f = x*x + x*y, c = x*x + y*y at
 * q = 0 (groups, common, signed, variable, fractional): singular
 * Hessians without the mask, the free entries with it, in the default
 * and in a second workspace, mask changes at the same point. */
static int case_pfgh(ASL *asl, const char *name)
{
	ASL_pfgh *pf = (ASL_pfgh*)asl;
	EvalWorkspace *ew, *other;
	real x[4] = {0., 2., 3., 0.}, h[16], y = 1., g[4], j[4];
	fint err = 0;
	size_t nx;
	int groups;

	CHECK(small(asl));
	groups = !strcmp(name, "groups");
	if (groups)
		CHECK(pf->P.nobjgroups && pf->P.ncongroups);
	if (!strcmp(name, "common"))
		CHECK(pf->P.nlhesfun);
	ew = asl->i.Ew0;
	other = ewalloc();
	CHECK(sphsetup(0, 0, 1, 1) > 0);
	xknowne(x, &err);
	CHECK(!err && singular(asl, ew, 0, &y, 0));
	CHECK(!repeat_mask(asl, ew, x, NULL));
	CHECK(singular(asl, ew, 0, &y, 0));
	if (!strcmp(name, "fractional")) {
		/* Both ordinary and signed powers have an active zero base. */
		objgrd(0, x, g, &err);
#ifdef WANT_INFNAN
		CHECK(!err && !isfinite(g[0]));
#else
		CHECK(err);
#endif
		jacval(x, j, &err);
#ifdef WANT_INFNAN
		CHECK(!err && !isfinite(j[0]));
#else
		CHECK(err);
#endif
		}
	nx = ew->nxval;
	setfixedmask(mask, 0);
	/* A direct Hessian call must refresh Lastx, including deferred errors. */
	sphese(h, 0, 0, &y, &err);
	CHECK(!err && ew->nxval != nx);
	nx = ew->nxval;
	CHECK(!check_free(asl, ew, x));
	CHECK(ew->nxval == nx);
	CHECK(!repeat_mask(asl, ew, x, mask));
	CHECK(!check_free(asl, ew, x) && ew->nxval == nx);
	xknowne_ew(other, x, &err);
	CHECK(!err && singular(asl, other, 0, &y, 0));
	setfixedmask_ew(other, mask, 0);
	CHECK(other->fixedmask && other->fixedmask != ew->fixedmask);
	CHECK(!check_free(asl, other, x));
	CHECK(!repeat_mask(asl, other, x, mask));
	setfixedmask(partial, 0);
	CHECK(singular(asl, ew, 0, &y, 0));
	CHECK(!repeat_mask(asl, ew, x, partial));
	CHECK(singular(asl, ew, 0, &y, 0));
	CHECK(!check_free(asl, other, x));
	setfixedmask(mask, 0);
	CHECK(!check_free(asl, ew, x));
	/* A power with a fixed base must still contribute its true value
	 * to the derivatives of expressions that use it. */
	xunknown();
	x[0] = 1.;
	objgrd(0, x, g, &err);
	CHECK(!err && near_value(g[1], groups ? 7. : 8.));
	jacval(x, j, &err);
	CHECK(!err && near_value(j[1], groups ? 6. : 5.));
	x[0] = 0.;
	CHECK(!check_free(asl, ew, x));
	setfixedmask(NULL, 0);
	CHECK(singular(asl, ew, 0, &y, 0));
	return 0;
	}

/* usage: fixedmask stub case fg|pfgh
 * The cases with their own function, and the readers they run with;
 * groups, common, signed, variable, fractional, rootcommon and reduced
 * run case_fg with fg and (except the last two) case_pfgh with pfgh. */
typedef int (*Case)(ASL*, int);
static const struct { const char *name; Case f; int fg, pfgh; } cases[] = {
	{ "nested",      case_nested,      0, 1 },
	{ "negative",    case_powers,      1, 1 },
	{ "origin",      case_powers,      1, 1 },
	{ "branchroot",  case_branchroot,  1, 1 },
	{ "project",     case_project,     0, 1 },
	{ "project1",    case_project,     0, 1 },
	{ "first",       case_first,       0, 1 },
	{ "sqrt",        case_sqrt,        1, 1 },
	{ "badop",       case_badop,       0, 1 },
	{ "endpoints",   case_endpoints,   1, 1 },
	{ "activity",    case_activity,    0, 1 },
	{ "aliases",     case_aliases,     0, 1 },
	{ "extrema",     case_extrema,     0, 1 },
	{ "conditional", case_conditional, 0, 1 },
	{ "reduced",     case_reduced,     0, 1 },
	{ "rootcommon",  case_rootcommon,  0, 1 },
	{ "unitpower",   case_unitpower,   1, 1 },
	};

int main(int argc, char **argv)
{
	ASL *asl;
	FILE *nl;
	int fg, i, k, rc;

	CHECK(argc == 4 && (!strcmp(argv[3], "fg") || !strcmp(argv[3], "pfgh")));
	fg = !strcmp(argv[3], "fg");
	asl = ASL_alloc(fg ? ASL_read_fg : ASL_read_pfgh);
	nl = jac0dim(argv[1], strlen(argv[1]));
	want_xpi0 = 1;
	if (!strcmp(argv[2], "project1"))
		Fortran = 1;
	CHECK(nl && !(fg ? fg_read(nl, ASL_return_read_err)
		: pfgh_read(nl, ASL_return_read_err)));
	k = -1;
	for(i = 0; i < (int)(sizeof(cases)/sizeof(cases[0])); ++i)
		if (!strcmp(argv[2], cases[i].name))
			k = i;
	if (k >= 0 && (fg ? cases[k].fg : cases[k].pfgh))
		rc = cases[k].f(asl, fg);
	else if (fg)	/* endpoints and sqrt have their own fg case */
		rc = case_fg(asl, argv[2]);
	else
		rc = case_pfgh(asl, argv[2]);
	if (!rc)
		ASL_free(&asl);
	return rc;
	}

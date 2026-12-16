/* Identities between the evaluation routines (solvers and solvers2).
 *
 * usage: idcheck stub reader seed
 *   reader: fg | fgh | pfg | pfgh   (Hessian checks with fgh and pfgh;
 *           solvers2: fg | pfgh)
 *   seed:   0 = start point, k > 0 = k-th perturbed point (as derivcheck)
 *
 * Needs no expected values: each check compares two ways of computing the
 * same thing, as "Hooking Your Solver to AMPL" documents them.
 *   written    conval, jacval, objgrd write every element they own (the
 *              arrays are filled with a marker first)
 *   conival    conival(i) equals conval's element i
 *   congrd     congrd_mode 0 (dense, zero elsewhere), 1 (compact, in the
 *              order of Cgrad[i]) and 2 (at goff) give jacval's row i
 *   conjac     with n_conjac = [1, n_con-1), conval and jacval write the
 *              rows in range only, with the same values
 *   hvcomp     the columns hvcomp(e_j) equal fullhes (pfgh); with fgh,
 *              which has no fullhes, they stand in for it below
 *   duthes     the upper triangle of fullhes, by columns; fullhes is
 *              symmetric and writes all n_var x n_var elements
 *   weights    nobj = k equals nobj = -1 with OW = e_k; nobj = k with OW
 *              and Y, called for each k in turn at a new point, gives
 *              what it gives as the first call there; the Hessian is
 *              linear in (OW, Y): H(a, b) = H(a, 0) + H(0, b),
 *              H(2a, 2b) = 2 H(a, b); zero for zero or null weights
 *   sphes      for uptri 0, 1, 2: the rows of each column ascend and lie
 *              in the triangle asked for, every nonzero of fullhes there
 *              is in the pattern, sphes gives fullhes's values
 *
 * usage: idcheck stub reader seed mode    (scaling, Hooking's conscale,
 *   varscale, lagscale): the file is read twice; the second copy gets
 *   conscale(i, cs[i]) and varscale(j, vs[j]) with scales of both signs,
 *   and with fgh or pfgh lagscale(sigma).  mode:
 *     scale     conscale, varscale, then lagscale(-1)
 *     lagfirst  lagscale(-1), then conscale, varscale
 *     conival   as scale, also checking conival (the other modes do not)
 *     lag2      lagscale(2), then lagscale(-1.5): sigma = -1.5 (Hooking:
 *               "specifies the extra scaling factor"); no other scaling
 *   Expected, at y = x / vs (the scaled copy's variables): bounds and X0
 *   divided by vs, constraint bounds times cs (both interchanged for a
 *   negative scale), pi0 divided by cs*sigma (lagscale divides pi0 too,
 *   so that sigma*pi0 keeps the dual's sign; not in lag2); objval
 *   unchanged, objgrd[j] * vs[j], conval[i] * cs[i],
 *   jacval[i,j] * cs[i]*vs[j]; fullhes, sphes, hvcomp with Y equal to
 *   vs[i]*vs[j] times the unscaled Hessian with Y[i]*sigma*cs[i].
 *
 * usage: idcheck stub reader seed qp    (quadratic functions; reader qp,
 *   fg or pfgh): for every objective and constraint, degree_ASL is 3
 *   exactly when nqpcheck returns -1, 2 when it returns a count (0 when
 *   the quadratic terms cancel),
 *   0 or 1 when 0; mqpcheckv returns the same count.  Where quadratic or
 *   linear, the Q of nqpcheck and of mqpcheckv (on separate copies: each
 *   replaces the function by its constant) equals the Hessian of
 *   pfgh_read, and Q, the updated Ograd/Cgrad coefficients and the
 *   constant (objconst, or the shift of the constraint's bounds) give
 *   pfgh_read's value 0.5 x'Qx + c'x + c0 and gradient Qx + c.
 *   nqpcheck must set its three pointer arguments (null for a linear or
 *   constant function), whatever they held before the call.
 *
 * An evaluation error at the point skips the checks it affects.
 * Output: a line per mismatch, then "idcheck: N checks, M mismatches".
 * Exit status 0, 3 if a check failed, 2 for a usage error.
 * Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include "asl.h"
#include <float.h>
#include <math.h>
#include <string.h>

#define MARK -1234.5678	/* an element nobody wrote */

static ASL *asl;
static int nchecks, nbad;
static unsigned long long rs = 12345;

 static double
rnd(void)	/* uniform in (0,1) */
{
	rs = rs * 6364136223846793005ULL + 1442695040888963407ULL;
	return ((rs >> 11) + 0.5) / 9007199254740992.0;
}

/* a == b within rounding of the sizes involved.  An infinity must be
 * matched exactly (the tolerance would grow to infinity with it) and a NaN
 * is never the same (a - b is then NaN, and the test fails). */
 static void
same(const char *what, int i, int j, real a, real b)
{
	++nchecks;
	if (a == b || (fabs(a) <= DBL_MAX && fabs(b) <= DBL_MAX
	 && fabs(a - b) <= 1e-9 * (1. + fabs(a) + fabs(b))))
		return;
	if (++nbad <= 50)
		printf("%s %d %d: %.17g vs %.17g\n", what, i, j, a, b);
}

 static void
fill(real *a, size_t n)
{
	while(n > 0)
		a[--n] = MARK;
}

 static real*
vec(size_t n)
{
	return (real*)Malloc((n ? n : 1)*sizeof(real));
}

 static int
reader_code(const char *r)
{
	if (!strcmp(r, "fg") || !strcmp(r, "qp"))
		return ASL_read_fg;
	if (!strcmp(r, "fgh"))
		return ASL_read_fgh;
	if (!strcmp(r, "pfg"))
		return ASL_read_pfg;
	if (!strcmp(r, "pfgh"))
		return ASL_read_pfgh;
	fprintf(stderr, "unknown reader %s\n", r);
	exit(2);
	return 0;
}

/* The point of derivcheck: X0 (perturbed for seed > 0) strictly inside
 * the bounds. */
 static void
make_point(real *x, int seed)
{
	int j, k;
	real lb, ub, w;

	for(k = 0; k < 17*seed; ++k)
		rnd();
	for(j = 0; j < n_var; ++j) {
		lb = LUv[2*j];
		ub = LUv[2*j+1];
		x[j] = X0[j];
		if (seed)
			x[j] += (rnd() - .3) * .4 * (1. + fabs(x[j]));
		if (x[j] <= lb || x[j] >= ub) {
			w = seed ? rnd() : .5;
			if (lb > negInfinity && ub < Infinity)
				x[j] = lb + (.1 + .8*w) * (ub - lb);
			else if (lb > negInfinity)
				x[j] = lb + .1 + w;
			else if (ub < Infinity)
				x[j] = ub - .1 - w;
			}
		}
}

/* Every element of a[0..n) written (no marker left). */
 static void
written(const char *what, real *a, size_t n)
{
	size_t k;

	for(k = 0; k < n; ++k)
		same(what, (int)k, 0, a[k] == MARK, 0);
}

/* congrd in congrd_mode m against jacval's J for constraint i. */
 static void
congrd_check(int m, int i, real *x, real *J)
{
	cgrad *cg;
	fint ne = 0;
	int j, k;
	real *e, *g;
	size_t n = m == 2 ? nzc : n_var;

	g = vec(n);
	fill(g, n);
	asl->i.congrd_mode = m;
	congrd(i, x, g, &ne);
	asl->i.congrd_mode = 0;
	if (ne)
		goto done;
	if (m == 0) {
		e = vec(n_var);
		for(j = 0; j < n_var; ++j)
			e[j] = 0.;
		for(cg = Cgrad[i]; cg; cg = cg->next)
			e[cg->varno] = J[cg->goff];
		for(j = 0; j < n_var; ++j)
			same("congrd0", i, j, g[j], e[j]);
		free(e);
		}
	else
		for(k = 0, cg = Cgrad[i]; cg; cg = cg->next, ++k)
			same(m == 1 ? "congrd1" : "congrd2", i, cg->varno,
				g[m == 1 ? k : cg->goff], J[cg->goff]);
 done:
	free(g);
}

/* conval and jacval on the rows [1, n_con-1) only. */
 static void
conjac_check(real *x, real *c, real *J)
{
	cgrad *cg;
	fint ne = 0;
	int i, a = 1, b = n_con - 1;
	real *c2 = vec(n_con), *J2 = vec(nzc);

	fill(c2, n_con);
	fill(J2, nzc);
	n_conjac[0] = a;
	n_conjac[1] = b;
	conval(x, c2, &ne);
	if (!ne)
		jacval(x, J2, &ne);
	n_conjac[0] = 0;
	n_conjac[1] = n_con;
	for(i = 0; !ne && i < n_con; ++i) {
		if (i < b - a)
			same("conjac-conval", i + a, 0, c2[i], c[i + a]);
		else
			same("conjac-conval-beyond", i, 0, c2[i], MARK);
		for(cg = Cgrad[i]; cg; cg = cg->next)
			same("conjac-jacval", i, cg->varno, J2[cg->goff],
				i >= a && i < b ? J[cg->goff] : MARK);
		}
	free(c2);
	free(J2);
}

/* First-order identities; returns 1 if the point has no evaluation
 * error (the Hessian checks need one). */
 static int
first_order(real *x)
{
	fint ne = 0;
	int i, k, ok = 1;
	real *c = vec(n_con), *g = vec(n_var), *J = vec(nzc);

	fill(c, n_con);
	fill(J, nzc);
	if (n_con) {
		conval(x, c, &ne);
		if (!ne)
			jacval(x, J, &ne);
		}
	if (ne) {
		printf("skip: constraint evaluation error\n");
		ok = 0;
		}
	else if (n_con) {
		written("conval-written", c, n_con);
		written("jacval-written", J, nzc);
		for(i = 0; i < n_con; ++i) {
			same("conival", i, 0, conival(i, x, &ne), c[i]);
			for(k = 0; k < 3; ++k)
				congrd_check(k, i, x, J);
			}
		if (n_con >= 3)
			conjac_check(x, c, J);
		}
	for(k = 0; k < n_obj; ++k) {
		fill(g, n_var);
		ne = 0;
		objgrd(k, x, g, &ne);
		if (ne)
			ok = 0;
		else
			written("objgrd-written", g, n_var);
		}
	free(c);
	free(g);
	free(J);
	return ok;
}

static int fullok;	/* pfgh: fullhes, duthes, sphes; fgh: hvcomp only */

/* The Hessian by columns: hvcomp with the unit vectors. */
 static void
hvcols(real *H, int nobj, real *ow, real *y)
{
	int j;
	real *P = vec(n_var);

	for(j = 0; j < n_var; ++j) {
		memset(P, 0, n_var*sizeof(real));
		P[j] = 1.;
		hvcomp(H + (size_t)j*n_var, P, nobj, ow, y);
		}
	free(P);
}

/* The Hessian into a fresh n_var x n_var array (marker first): fullhes,
 * or hvcomp's columns when the reader has no fullhes (fgh). */
 static real*
full(int nobj, real *ow, real *y)
{
	size_t n = n_var;
	real *H = vec(n*n);

	fill(H, n*n);
	if (fullok)
		fullhes(H, n_var, nobj, ow, y);
	else
		hvcols(H, nobj, ow, y);
	return H;
}

/* a == s*b element by element, or b zero when s is 0. */
 static void
same_matrix(const char *what, real *a, real *b, real s)
{
	int i, j;

	for(j = 0; j < n_var; ++j)
		for(i = 0; i < n_var; ++i)
			same(what, i, j, a[i + (size_t)j*n_var],
				b ? s*b[i + (size_t)j*n_var] : 0.);
}

/* fullhes writes everything and is symmetric; duthes is its upper
 * triangle by columns. */
 static void
dut_check(real *H, real *ow, real *y)
{
	int i, j;
	size_t k, n = n_var;
	real *D = vec(n*(n+1)/2);

	written("fullhes-written", H, n*n);
	for(j = 0; j < n_var; ++j)
		for(i = 0; i < j; ++i)
			same("fullhes-symmetric", i, j, H[i + j*n], H[j + i*n]);
	fill(D, n*(n+1)/2);
	duthes(D, -1, ow, y);
	written("duthes-written", D, n*(n+1)/2);
	for(j = 0, k = 0; j < n_var; ++j)
		for(i = 0; i <= j; ++i, ++k)
			same("duthes", i, j, D[k], H[i + j*n]);
	free(D);
}

/* nobj = k with OW and Y, for k = 0, 1, ... one after the other at a
 * new point (xknown, no evaluation there before: a solver that asks for
 * the Hessian of one objective at a time) with the same OW and Y: each
 * must give what the same call gives as the first one at that point,
 * and not reuse the state of the call for the objective before.  (With
 * nobj = k, fgh ignores OW and uses weight 1, pfgh uses OW[k]: so each
 * call is compared with the same call, not with OW = e_k.)  Ends at x
 * again. */
 static void
nobj_ow_check(real *x, real *ow, real *y)
{
	int j, k;
	real **H1, *H2, *x1;

	if (n_obj < 2)
		return;
	x1 = vec(n_var);
	for(j = 0; j < n_var; ++j)
		x1[j] = x[j] * (1. + 1e-3) + 1e-4;
	H1 = (real**)Malloc(n_obj*sizeof(real*));
	xknown(x1);
	for(k = 0; k < n_obj; ++k)
		H1[k] = full(k, ow, y);
	for(k = 0; k < n_obj; ++k) {
		xknown(x);	/* then x1 again: a new point, nothing to reuse */
		xknown(x1);
		H2 = full(k, ow, y);
		same_matrix("weights-nobj-ow", H1[k], H2, 1.);
		free(H2);
		free(H1[k]);
		}
	xknown(x);
	free(H1);
	free(x1);
}

/* Weights: nobj = k against OW = e_k; linearity; zero weights. */
 static void
weight_check(real *Hab, real *ow, real *y)
{
	int k;
	real *e, *H1, *H2, *z;

	e = vec(n_obj + n_con);
	for(k = 0; k < n_obj; ++k) {
		memset(e, 0, n_obj*sizeof(real));
		e[k] = 1.;
		H1 = full(k, 0, 0);
		H2 = full(-1, e, 0);
		same_matrix("weights-nobj", H1, H2, 1.);
		free(H1);
		free(H2);
		}
	H1 = full(-1, ow, 0);
	H2 = full(-1, 0, y);
	for(k = 0; k < n_var*n_var; ++k)
		H1[k] += H2[k];
	same_matrix("weights-sum", Hab, H1, 1.);
	free(H1);
	free(H2);
	for(k = 0; k < n_obj; ++k)
		ow[k] *= 2.;
	for(k = 0; k < n_con; ++k)
		y[k] *= 2.;
	H1 = full(-1, ow, y);
	same_matrix("weights-double", H1, Hab, 2.);
	free(H1);
	for(k = 0; k < n_obj; ++k)
		ow[k] /= 2.;
	for(k = 0; k < n_con; ++k)
		y[k] /= 2.;
	z = e;
	memset(z, 0, (n_obj + n_con)*sizeof(real));
	H1 = full(-1, z, z);
	same_matrix("weights-zero", H1, 0, 0.);
	free(H1);
	H1 = full(-1, 0, 0);
	same_matrix("weights-null", H1, 0, 0.);
	free(H1);
	free(e);
}

/* sphsetup's pattern and sphes's values for one uptri. */
 static void
sphes_check(int uptri, real *H, real *ow, real *y)
{
	char *in;
	fint *cs, *rn, nz;
	int i, j, r;
	size_t k, n = n_var;
	real *S;

	nz = sphsetup(-1, 1, 1, uptri);
	cs = sputinfo->hcolstarts;
	rn = sputinfo->hrownos;
	S = vec(nz);
	fill(S, nz);
	sphes(S, -1, ow, y);
	written("sphes-written", S, nz);
	in = (char*)Malloc(n*n);
	memset(in, 0, n*n);
	for(j = 0; j < n_var; ++j)
		for(k = cs[j]; k < cs[j+1]; ++k) {
			r = rn[k];
			same("sphes-ascending", r, j, k > cs[j] && r <= rn[k-1], 0);
			same("sphes-triangle", r, j,
				uptri == 1 ? r > j : uptri == 2 ? r < j : 0, 0);
			same("sphes", r, j, S[k], H[r + j*n]);
			in[r + j*n] = 1;
			}
	for(j = 0; j < n_var; ++j)
		for(i = 0; i < n_var; ++i)
			if (!(uptri == 1 && i > j) && !(uptri == 2 && i < j)
			 && H[i + j*n] != 0.)
				same("sphes-pattern", i, j, in[i + j*n], 1);
	free(in);
	free(S);
}

/* Evaluate gradients at x, as a solver would before the Hessian. */
 static int
gradients(real *x)
{
	fint ne = 0;
	int k;
	real *g = vec(n_var), *J = vec(nzc);

	for(k = 0; !ne && k < n_obj; ++k)
		objgrd(k, x, g, &ne);
	if (!ne && n_con)
		jacval(x, J, &ne);
	free(g);
	free(J);
	return ne == 0;
}

/* hvcomp's columns equal fullhes (pfgh). */
 static void
hv_check(real *H, real *ow, real *y)
{
	size_t n = n_var;
	real *C = vec(n*n);

	fill(C, n*n);
	hvcols(C, -1, ow, y);
	written("hvcomp-written", C, n*n);
	same_matrix("hvcomp-columns", C, H, 1.);
	free(C);
}

 static void
second_order(real *x)
{
	int i, u;
	real *H, *ow = vec(n_obj), *y = vec(n_con);

	for(i = 0; i < n_obj; ++i)
		ow[i] = rnd() + .5;
	for(i = 0; i < n_con; ++i)
		y[i] = rnd() - .3;
	if (!gradients(x)) {
		printf("skip: gradient evaluation error\n");
		return;
		}
	H = full(-1, ow, y);
	if (fullok) {
		dut_check(H, ow, y);
		for(u = 0; u < 3; ++u)
			sphes_check(u, H, ow, y);
		hv_check(H, ow, y);
		}
	weight_check(H, ow, y);
	nobj_ow_check(x, ow, y);
	free(H);
	free(ow);
	free(y);
}

/* Read stub with the reader into a new ASL (now the current one), with
 * X0 and pi0 supplied so that the file's values arrive. */
 static ASL*
load(char *stub, const char *reader)
{
	FILE *nl;

	asl = ASL_alloc(reader_code(reader));
	nl = jac0dim(stub, 0);
	X0 = (real*)M1zapalloc(n_var*sizeof(real));
	pi0 = (real*)M1zapalloc((n_con ? n_con : 1)*sizeof(real));
	if (!strcmp(reader, "qp")) {
		qp_read(nl, 0);
		return asl;
		}
	switch(asl->i.ASLtype) {
	  case ASL_read_fg:	fg_read(nl, 0); break;
#ifndef DERIVCHECK_ASL2
	  case ASL_read_pfg:	pfg_read(nl, 0); break;
	  case ASL_read_fgh:	fgh_read(nl, 0); break;
#endif
	  default:		pfgh_read(nl, 0);
	  }
	return asl;
}

/* ---- Scaling: A is the unscaled copy, B the scaled one. ---- */

static ASL *A, *B;
static real *cs, *vs, sigma = 1.;
static int check_pi0 = 1;
/* conival is checked in its own mode (conival), so that a defect there
 * does not hide the other scaling checks */
static int conival_mode;

/* Bounds l, u of an item scaled by s: times s (mul) or divided by s,
 * interchanged for s < 0; checked against B's bounds bl, bu. */
 static void
bounds_check(const char *what, int i, real l, real u, real s, int mul,
	real bl, real bu)
{
	real a, b;

	a = l > negInfinity ? (mul ? l*s : l/s) : s > 0 ? negInfinity : Infinity;
	b = u < Infinity ? (mul ? u*s : u/s) : s > 0 ? Infinity : negInfinity;
	same(what, i, 0, bl, s > 0 ? a : b);
	same(what, i, 1, bu, s > 0 ? b : a);
}

/* i-th lower or upper bound of an LU pair array (U null: interleaved). */
#define LO(L,U,i) ((U) ? (L)[i] : (L)[2*(i)])
#define UP(L,U,i) ((U) ? (U)[i] : (L)[2*(i)+1])

/* Bounds, X0, pi0 of the scaled copy. */
 static void
scale_arrays(void)
{
	Edaginfo *a = &A->i, *b = &B->i;
	int i, j;

	for(j = 0; j < a->n_var_; ++j) {
		bounds_check("scale-LUv", j, LO(a->LUv_, a->Uvx_, j),
			UP(a->LUv_, a->Uvx_, j), vs[j], 0,
			LO(b->LUv_, b->Uvx_, j), UP(b->LUv_, b->Uvx_, j));
		same("scale-X0", j, 0, b->X0_[j], a->X0_[j] / vs[j]);
		}
	for(i = 0; i < a->n_con_; ++i) {
		bounds_check("scale-LUrhs", i, LO(a->LUrhs_, a->Urhsx_, i),
			UP(a->LUrhs_, a->Urhsx_, i), cs[i], 1,
			LO(b->LUrhs_, b->Urhsx_, i), UP(b->LUrhs_, b->Urhsx_, i));
		if (check_pi0)
			same("scale-pi0", i, 0, b->pi0_[i],
				a->pi0_[i] / (cs[i]*sigma));
		}
}

/* Values and first derivatives: A at x, B at y = x / vs. */
 static int
scale_first(real *x, real *y)
{
	cgrad *cg;
	fint ne = 0, neb = 0;
	int i, j, k, n = A->i.n_var_, m = A->i.n_con_;
	real *ca = vec(m), *cb = vec(m), *ga = vec(n), *gb = vec(n);
	real *Ja, *Jb, fa, fb;

	Ja = vec(A->i.nzc_);
	Jb = vec(A->i.nzc_);
	for(k = 0; !ne && !neb && k < A->i.n_obj_; ++k) {
		asl = A;
		fa = objval(k, x, &ne);
		if (!ne)
			objgrd(k, x, ga, &ne);
		asl = B;
		fb = objval(k, y, &neb);
		if (!neb)
			objgrd(k, y, gb, &neb);
		if (ne || neb)
			break;
		same("scale-objval", k, 0, fb, fa);
		for(j = 0; j < n; ++j)
			same("scale-objgrd", k, j, gb[j], vs[j]*ga[j]);
		}
	if (m && !ne && !neb) {
		asl = A;
		conval(x, ca, &ne);
		if (!ne)
			jacval(x, Ja, &ne);
		asl = B;
		conval(y, cb, &neb);
		if (!neb)
			jacval(y, Jb, &neb);
		}
	if (m && !ne && !neb)
		for(i = 0; i < m; ++i) {
			same("scale-conval", i, 0, cb[i], cs[i]*ca[i]);
			if (conival_mode)
				same("scale-conival", i, 0,
					conival(i, y, &neb), cs[i]*ca[i]);
			for(cg = A->i.Cgrad_[i]; cg; cg = cg->next)
				same("scale-jacval", i, cg->varno, Jb[cg->goff],
					cs[i]*vs[cg->varno]*Ja[cg->goff]);
			}
	if (ne || neb)
		printf("skip: evaluation error (%d %d)\n", (int)ne, (int)neb);
	free(ca); free(cb); free(ga); free(gb); free(Ja); free(Jb);
	return !ne && !neb;
}

/* fullhes, sphes, hvcomp of B with (OW, Y) against vs[i]*vs[j] times
 * A's fullhes with (OW, sigma*cs*Y). */
 static void
scale_second(real *x, real *y)
{
	fint *cst, *rn, nz;
	int i, j, n = A->i.n_var_, m = A->i.n_con_;
	size_t k;
	real *E, *H, *HV, *P, *S, *ow, *yd, *ys, t;

	ow = vec(A->i.n_obj_);
	yd = vec(m);
	ys = vec(m);
	P = vec(n);
	HV = vec(n);
	for(i = 0; i < A->i.n_obj_; ++i)
		ow[i] = rnd() + .5;
	for(i = 0; i < m; ++i) {
		yd[i] = rnd() - .3;
		ys[i] = sigma*cs[i]*yd[i];
		}
	for(j = 0; j < n; ++j)
		P[j] = rnd() - .5;
	asl = A;
	if (!gradients(x))
		goto done;
	E = full(-1, ow, ys);
	for(j = 0; j < n; ++j)
		for(i = 0; i < n; ++i)
			E[i + (size_t)j*n] *= vs[i]*vs[j];
	asl = B;
	if (!gradients(y))
		goto done1;
	H = full(-1, ow, yd);
	same_matrix("scale-hessian", H, E, 1.);
	free(H);
	if (!fullok)
		goto hv;
	nz = sphsetup(-1, 1, 1, 0);
	cst = sputinfo->hcolstarts;
	rn = sputinfo->hrownos;
	S = vec(nz);
	sphes(S, -1, ow, yd);
	for(j = 0; j < n; ++j)
		for(k = cst[j]; k < cst[j+1]; ++k)
			same("scale-sphes", rn[k], j, S[k], E[rn[k] + (size_t)j*n]);
	free(S);
 hv:
	hvcomp(HV, P, -1, ow, yd);
	for(i = 0; i < n; ++i) {
		for(t = 0., j = 0; j < n; ++j)
			t += E[i + (size_t)j*n]*P[j];
		same("scale-hvcomp", i, 0, HV[i], t);
		}
 done1:
	free(E);
 done:
	free(ow); free(yd); free(ys); free(P); free(HV);
}

/* Scales of both signs; exact in binary except 1.5 and -3. */
 static void
scale_apply(const char *mode, int hes)
{
	static real cv[3] = { 2., -.5, 4. }, vv[3] = { -3., .25, 1.5 };
	fint ne = 0;
	int i, lag2 = !strcmp(mode, "lag2"), first = !strcmp(mode, "lagfirst");

	cs = vec(n_con);
	vs = vec(n_var);
	for(i = 0; i < n_con; ++i)
		cs[i] = lag2 ? 1. : cv[i % 3];
	for(i = 0; i < n_var; ++i)
		vs[i] = lag2 ? 1. : vv[i % 3];
	if (hes && (first || lag2)) {
		lagscale(lag2 ? 2. : -1., &ne);
		if (lag2)
			lagscale(-1.5, &ne);
		sigma = lag2 ? -1.5 : -1.;
		check_pi0 = !lag2;
		}
	for(i = 0; !lag2 && i < n_con; ++i)
		conscale(i, cs[i], &ne);
	for(i = 0; !lag2 && i < n_var; ++i)
		varscale(i, vs[i], &ne);
	if (hes && !first && !lag2) {
		lagscale(-1., &ne);
		sigma = -1.;
		}
	if (ne)
		printf("scaling call error %d\n", (int)ne);
}

 static void
scale_check(char *stub, const char *reader, int seed, const char *mode,
	int hes)
{
	int j;
	real *x, *y;

	conival_mode = !strcmp(mode, "conival");
	A = load(stub, reader);
	x = vec(n_var);
	make_point(x, seed);
	B = load(stub, reader);
	scale_apply(mode, hes);
	scale_arrays();
	y = vec(n_var);
	for(j = 0; j < n_var; ++j)
		y[j] = x[j] / vs[j];
	if (scale_first(x, y) && hes)
		scale_second(x, y);
	free(x);
	free(y);
	ASL_free(&B);
	ASL_free(&A);
}

/* ---- QP detection: nqpcheck on A, mqpcheckv on C (each consumes the
 * function: with arrays requested it replaces the nonlinear part by its
 * constant), reference values from B (pfgh_read). ---- */

static ASL *C;

/* The Hessian of function co of B (objective co >= 0, constraint
 * -1 - co) at the point of B's last gradient evaluation. */
 static real*
fun_hessian(int co)
{
	real *H, *y;

	asl = B;
	if (co >= 0)
		return full(co, 0, 0);
	y = vec(n_con);
	memset(y, 0, n_con*sizeof(real));
	y[-1 - co] = 1.;
	H = full(-1, 0, y);
	free(y);
	return H;
}

/* Value and dense gradient of function co of B at x; 0 on error. */
 static int
fun_value(int co, real *x, real *f, real *g)
{
	fint ne = 0;

	asl = B;
	if (co >= 0) {
		*f = objval(co, x, &ne);
		if (!ne)
			objgrd(co, x, g, &ne);
		}
	else {
		*f = conival(-1 - co, x, &ne);
		if (!ne)
			congrd(-1 - co, x, g, &ne);
		}
	return !ne;
}

/* Linear coefficients and constant of function co of X after X's QP
 * check: Ograd/Cgrad coefficients; the objective's constant is objconst,
 * a constraint's constant is the shift of its bounds against B's. */
 static real
fun_linear(ASL *X, int co, real *c)
{
	cgrad *cg;
	ograd *og;
	int i = -1 - co;
	real lb, lx;

	memset(c, 0, X->i.n_var_*sizeof(real));
	asl = X;
	if (co >= 0) {
		for(og = Ograd[co]; og; og = og->next)
			c[og->varno] = og->coef;
		return objconst(co);
		}
	for(cg = Cgrad[i]; cg; cg = cg->next)
		c[cg->varno] = cg->coef;
	lx = LO(LUrhs, Urhsx, i);
	lb = LO(B->i.LUrhs_, B->i.Urhsx_, i);
	if (lx <= negInfinity) {
		lx = UP(LUrhs, Urhsx, i);
		lb = UP(B->i.LUrhs_, B->i.Urhsx_, i);
		}
	return lx < Infinity && lx > negInfinity ? lb - lx : 0.;
}

/* Q, linear part and constant of X against B's value, gradient and
 * Hessian at x. */
 static void
qp_against(const char *who, ASL *X, int co, real *Q, real *x, real *H,
	real f, real *g)
{
	char what[40];
	int i, j, n = B->i.n_var_;
	real c0, *c = vec(n), t, v;

	c0 = fun_linear(X, co, c);
	snprintf(what, sizeof(what), "%s-hessian", who);
	same_matrix(what, Q, H, 1.);
	for(v = c0, i = 0; i < n; ++i) {
		for(t = c[i], j = 0; j < n; ++j)
			t += Q[i + (size_t)j*n]*x[j];
		snprintf(what, sizeof(what), "%s-grad", who);
		same(what, co, i, g[i], t);
		v += (.5*(t - c[i]) + c[i])*x[i];
		}
	snprintf(what, sizeof(what), "%s-value", who);
	same(what, co, 0, f, v);
	free(c);
}

/* Dense n x n Q of nqpcheck's arrays (Fortran 0). */
 static real*
dense_nq(int n, fint nz, fint *row, fint *col, real *d)
{
	int j;
	fint k;
	real *Q = vec((size_t)n*n);

	memset(Q, 0, (size_t)n*n*sizeof(real));
	for(j = 0; nz > 0 && j < n; ++j)
		for(k = col[j]; k < col[j+1]; ++k)
			Q[row[k] + (size_t)j*n] += d[k];
	return Q;
}

/* Dense n x n Q of mqpcheckv's QPinfo. */
 static real*
dense_qpi(int n, QPinfo *qi)
{
	int i;
	size_t k;
	real *Q = vec((size_t)n*n);

	memset(Q, 0, (size_t)n*n*sizeof(real));
	for(i = 0; qi && i < qi->nc; ++i)
		for(k = qi->colbeg[i]; k < qi->colbeg[i+1]; ++k)
			Q[qi->rowno[k] + (size_t)qi->colno[i]*n] += qi->delsq[k];
	return Q;
}

/* One function: degree against nqpcheck; nqpcheck against mqpcheckv;
 * both against B. */
 static void
qp_one(int co, real *x, void **vdeg, void **vqp)
{
	QPinfo *qi = 0;
	fint *col, *col0, nq, *row, *row0;
	int deg, n = B->i.n_var_;
	ssize_t nv;
	real f, *g = vec(n), *H, *QA, *QC, *d, *d0;

	asl = A;
	deg = degree_ASL(asl, co, vdeg);
	/* Hooking: nqpcheck "sets its pointer arguments".  Start them at
	 * blocks of our own: one left in place was not set (it is then
	 * M1record-ed by nqpcheck and freed by ASL_free, so not freed here). */
	row = (fint*)Malloc(sizeof(fint));
	col = (fint*)Malloc(sizeof(fint));
	d = (real*)Malloc(sizeof(real));
	row0 = row;
	col0 = col;
	d0 = d;
	nq = nqpcheck(co, &row, &col, &d);
	same("qp-unset-arrays", co, 0, row == row0 || col == col0 || d == d0, 0);
	if (row != row0 && col != col0 && d != d0) {
		free(row0);
		free(col0);
		free(d0);
		}
	asl = C;
	nv = mqpcheckv(co, &qi, vqp);
	/* degree is structural: a degree-2 function whose quadratic terms
	 * cancel, e.g. (x - d)^2 with d = x, has nqpcheck 0. */
	if (!(deg == 3 ? nq == -1 : deg == 2 ? nq >= 0 : nq == 0))
		printf("qp-degree-detail co %d: degree %d, nqpcheck %ld\n",
			co, deg, (long)nq);
	same("qp-degree", co, deg, deg == 3 ? nq == -1 : deg == 2 ? nq >= 0
		: nq == 0, 1);
	same("qp-mqpcheckv-count", co, 0, (real)nv, (real)nq);
	if (nq < 0 || nv < 0 || !fun_value(co, x, &f, g))
		goto done;
	QA = dense_nq(n, nq, row, col, d);
	QC = dense_qpi(n, qi);
	H = fun_hessian(co);
	qp_against("nqpcheck", A, co, QA, x, H, f, g);
	qp_against("mqpcheckv", C, co, QC, x, H, f, g);
	free(QA);
	free(QC);
	free(H);
 done:
	if (qi)
		free(qi);
	free(g);
}

 static void
qp_check(char *stub, const char *reader, int seed)
{
	int co;
	void *vdeg = 0, *vqp = 0;
	real *x;

	A = load(stub, reader);
	C = load(stub, reader);
	B = load(stub, "pfgh");
	x = vec(n_var);
	make_point(x, seed);
	if (!gradients(x))
		printf("skip: gradient evaluation error\n");
	else
		for(co = -n_con; co < n_obj; ++co)
			qp_one(co, x, &vdeg, &vqp);
	if (vdeg)
		free(vdeg);
	asl = C;
	if (vqp)
		mqpcheckv_free(&vqp);
	free(x);
	ASL_free(&B);
	ASL_free(&C);
	ASL_free(&A);
}

 int
main(int argc, char **argv)
{
	int hes;
	real *x;

	if (argc != 4 && argc != 5) {
		fprintf(stderr, "usage: idcheck stub reader seed [mode]\n");
		return 2;
		}
#ifdef DERIVCHECK_ASL2
	if (!strcmp(argv[2], "fgh") || !strcmp(argv[2], "pfg")) {
		fprintf(stderr, "solvers2 has no %s_read\n", argv[2]);
		return 2;
		}
#endif
	hes = !strcmp(argv[2], "fgh") || !strcmp(argv[2], "pfgh");
	fullok = !strcmp(argv[2], "pfgh");
	if (argc == 5 && !strcmp(argv[4], "qp")) {
		fullok = 1;
		qp_check(argv[1], argv[2], atoi(argv[3]));
		}
	else if (argc == 5)
		scale_check(argv[1], argv[2], atoi(argv[3]), argv[4], hes);
	else {
		load(argv[1], argv[2]);
		x = vec(n_var);
		make_point(x, atoi(argv[3]));
		if (first_order(x) && hes)
			second_order(x);
		free(x);
		ASL_free(&asl);
		}
	printf("idcheck: %d checks, %d mismatches\n", nchecks, nbad);
	return nbad ? 3 : 0;
}

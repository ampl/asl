/* sph2check stub [points]
 *
 * The sparsity structure of sphes must not depend on the point at which
 * sphsetup ran (pfgh_read, both libraries).
 *
 * For each pair of points (a, b): the functions are evaluated at a,
 * sphsetup is called, the functions are evaluated at b and sphes gives
 * the Hessian of the Lagrangian there.  A second, freshly read copy of
 * the problem is evaluated at b only, set up there, and gives the
 * reference.  Both Hessians, scattered into full upper triangles, must
 * agree: an entry that the first structure lacks because a derivative
 * happened to be 0 at a (an inactive "less", a branch not taken) is
 * missing or added to another entry.
 *
 * The points are the start point and "points" (default 8) pseudo-random
 * points spread over the box of the variable bounds (an unbounded side:
 * 1 + |c| beyond c, c being the start value moved into the bound on the
 * other side), so that conditions and branches differ between them;
 * every pair (start, p) is run in both orders.  A pair with an evaluation
 * error at either point is skipped.
 *
 * The summary line also counts the compared pairs whose two structures
 * (set up at a and at b) differ: only those show that the points took
 * different branches; with none, the fixture tests little here.
 *
 * Exit status: 0 = agreement, 3 = a difference (entries must be equal up
 * to 1e-9 (1 + |a| + |b|) when both are finite, otherwise the same value:
 * an infinity agrees only with the same infinity, a NaN with nothing),
 * 4 = no pair could be compared, 2 = usage error.
 */
#include <float.h>
#include <string.h>
#include "asl_pfgh.h"

static const char *stub;
static int nbad, ncompared, nstruct;

/* A fresh copy of the problem; *px0 gets its start point. */
 static ASL *
read_problem(real **px0)
{
	ASL *asl = ASL_alloc(ASL_read_pfgh);
	FILE *nl = jac0dim((char*)stub, (fint)strlen(stub));

	X0 = (real*)Malloc(n_var*sizeof(real));
	pfgh_read(nl, 0);
	*px0 = X0;
	return asl;
}

/* Evaluates all functions at x; returns nonzero after an error. */
 static int
evaluate(ASL *asl, real *x)
{
	fint ne = 0;
	real *c = (real*)Malloc((n_con + 1)*sizeof(real));

	if (n_obj)
		objval(0, x, &ne);
	if (n_con && !ne)
		conval(x, c, &ne);
	free(c);
	return ne != 0;
}

/* Lagrangian weights of the constraints: all different, none 0. */
 static real *
weights(ASL *asl)
{
	int i;
	real *y = (real*)Malloc((n_con + 1)*sizeof(real));

	for (i = 0; i < n_con; i++)
		y[i] = 1. + .25*(i % 5);
	return y;
}

/* The Hessian at xb as a full upper triangle D (n_var x n_var), with the
 * structure set up at xa (after the evaluations there).  Returns nonzero
 * after an evaluation error. */
 static int
hessian(ASL *asl, real *xa, real *xb, real *D)
{
	fint j, k, nz;
	int nobj = n_obj > 0 ? 0 : -1, n = n_var;
	real *H, *y;

	if (evaluate(asl, xa))
		return 1;
	nz = sphsetup(nobj, 0, n_con > 0, 1);
	if (evaluate(asl, xb))
		return 1;
	y = weights(asl);
	H = (real*)Malloc((nz + 1)*sizeof(real));
	sphes(H, nobj, 0, n_con ? y : 0);
	memset(D, 0, (size_t)n*n*sizeof(real));
	for (j = 0; j < n; j++)
		for (k = sputinfo->hcolstarts[j]; k < sputinfo->hcolstarts[j+1]; k++)
			D[sputinfo->hrownos[k] + (size_t)n*j] += H[k];
	free(H);
	free(y);
	return 0;
}

/* Equal up to rounding when both are finite; otherwise equal (the same
 * infinity).  A NaN is never equal. */
 static int
same(real a, real b)
{
	if (a == b)
		return 1;
	if (!(fabs(a) <= DBL_MAX && fabs(b) <= DBL_MAX))
		return 0;	/* Inf - x is Inf, which the test below accepts */
	return fabs(a - b) <= 1e-9*(1. + fabs(a) + fabs(b));
}

/* Do the sphes structures of two instances of the problem differ? */
 static int
structure_differs(ASL *a1, ASL *a2, int n)
{
	ASL *asl = a1;
	SputInfo *s1 = sputinfo;
	fint k, nz;

	asl = a2;
	nz = s1->hcolstarts[n];
	if (nz != sputinfo->hcolstarts[n])
		return 1;
	for (k = 0; k <= n; k++)
		if (s1->hcolstarts[k] != sputinfo->hcolstarts[k])
			return 1;
	for (k = 0; k < nz; k++)
		if (s1->hrownos[k] != sputinfo->hrownos[k])
			return 1;
	return 0;
}

/* Point k (k >= 1) of the sequence: every variable at a pseudo-random
 * place of its box (a linear congruential generator, so that the points
 * are the same on every platform). */
 static void
spread_point(ASL *asl, int k, const real *x0, real *x)
{
	unsigned long seed;
	int i;
	real c, lo, hi, t;

	seed = 12345u + 7919u*(unsigned long)k;
	for (i = 0; i < n_var; i++) {
		seed = (seed*1103515245u + 12345u) & 0x7fffffffu;
		t = .02 + .96*(real)seed/2147483648.;
		lo = LUv[2*i];
		hi = LUv[2*i+1];
		/* the centre of a missing side: x0 moved into the other bound,
		 * so that the box is never empty */
		c = x0[i];
		if (lo > negInfinity && c < lo)
			c = lo;
		if (hi < Infinity && c > hi)
			c = hi;
		if (lo <= negInfinity)
			lo = c - 1. - fabs(c);
		if (hi >= Infinity)
			hi = c + 1. + fabs(c);
		x[i] = lo + t*(hi - lo);
		}
}

/* Structure set up at xa, Hessian at xb, against a fresh copy at xb. */
 static void
compare_pair(const char *what, int k, real *xa, real *xb, int n)
{
	real *D1, *D2, *x1, *x2;
	ASL *a1 = read_problem(&x1), *a2 = read_problem(&x2);
	int i, j;

	D1 = (real*)Malloc(2*((size_t)n*n + 1)*sizeof(real));
	D2 = D1 + (size_t)n*n + 1;
	if (hessian(a1, xa, xb, D1) || hessian(a2, xb, xb, D2))
		printf("%s %d: evaluation error, skipped\n", what, k);
	else {
		ncompared++;
		nstruct += structure_differs(a1, a2, n);
		for (j = 0; j < n; j++)
			for (i = 0; i <= j; i++)
				if (!same(D1[i + (size_t)n*j], D2[i + (size_t)n*j])) {
					nbad++;
					printf("MISMATCH %s %d: H[%d,%d] = %.12g, "
						"with a fresh setup %.12g\n", what, k,
						i, j, D1[i + (size_t)n*j],
						D2[i + (size_t)n*j]);
					}
		}
	free(D1);
	ASL_free(&a1);
	ASL_free(&a2);
	free(x1);
	free(x2);
}

 int
main(int argc, char **argv)
{
	ASL *asl;
	int k, n, npoints = argc > 2 ? atoi(argv[2]) : 8;
	real *x, *x0, *xs;

	if (argc < 2) {
		fprintf(stderr, "usage: sph2check stub [points]\n");
		return 2;
		}
	stub = argv[1];
	asl = read_problem(&x0);	/* kept for the bounds and the start */
	n = n_var;
	x = (real*)Malloc(2*(n + 1)*sizeof(real));
	xs = x + n + 1;
	memcpy(xs, x0, n*sizeof(real));
	for (k = 1; k <= npoints; k++) {
		spread_point(asl, k, xs, x);
		compare_pair("setup at the start, sphes at point", k, xs, x, n);
		compare_pair("sphes at the start, setup at point", k, x, xs, n);
		}
	printf("sph2check: n=%d, %d pairs compared, %d with another structure, "
		"%d mismatches\n", n, ncompared, nstruct, nbad);
	free(x);
	ASL_free(&asl);
	free(x0);
	return nbad ? 3 : ncompared ? 0 : 4;
}

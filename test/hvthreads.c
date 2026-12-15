/* Hessian-vector products of solvers2 with helper threads (hesvecth),
 * compared with serial products.
 *
 * usage: hvthreads stub [nthreads]
 * Each case reads the model afresh (pfgh_read, ihd_limit 100), sets
 * hesvecth to nthreads (default 4) and makes a short sequence of calls;
 * the result of the last call is compared with hvcomp on a separate copy
 * with hesvecth 0 at the same point, direction and weights.
 *   p, P   a second hvcomp with a new direction array, or the same array
 *          changed in place;
 *   y, Y   likewise with the constraint weights;
 *   i      sph_opts 256: hvinit then hvcomp, twice, with new weights;
 *   e      an explicit workspace: the default one holds x0 (with hvinit),
 *          the explicit one x0 and then x1; hvcomp_ew on it must give the
 *          product at x1 and leave x1 in it (E: a serial product in it
 *          afterwards);
 *   g      hesvecth 2, then nthreads (more workers than the first call
 *          had), for hvcomp; G the same for hvinit with sph_opts 256.
 *          ASL_free must then release everything once.
 * x0 is the start point, x1 a point near it within the bounds.
 * Exit status: 3 on a mismatch, 4 when the model has no ranges or
 * constraints, or an evaluation error (nothing to check).
 */
#include <string.h>
#include "asl_pfgh.h"

static ASL *asl;
static char *stub;
static int nth = 4, bad, nv, nc;	/* nv, nc: n_var, n_con */
static real *Xa, *Xb, *Pa, *Pb, *Ya, *Yb;
static Jmp_buf evalerr;	/* derivative errors: nothing to compare */

 static ASL*
open_model(int threads, int opts)
{
	FILE *nl;

	asl = ASL_alloc(ASL_read_pfgh);
	if (!(nl = jac0dim(stub, (fint)strlen(stub))))
		exit(2);
	ihd_limit = 100;
	want_xpi0 = 1;	/* the start point */
	if (pfgh_read(nl, ASL_return_read_err))
		exit(2);
	err_jmp1 = &evalerr;
	((ASL_pfgh*)asl)->P.hesvecth = threads;
	((ASL_pfgh*)asl)->P.sph_opts = opts;
	return asl;
	}

/* Functions at x in the workspace ew (0: the default one). */
 static void
eval_at(EvalWorkspace *ew, real *x)
{
	fint ne = 0;
	real *c = (real*)Malloc((n_con + 1)*sizeof(real));

	if (!ew)
		ew = asl->i.Ew0;
	xknowne_ew(ew, x, &ne);
	if (n_obj)
		objval_ew(ew, 0, x, &ne);
	conval_ew(ew, x, c, &ne);
	free(c);
	if (ne) {
		printf("evaluation error: nothing compared\n");
		exit(4);
		}
	}

 static real*
vec(void)
{
	return (real*)Malloc(nv*sizeof(real));
	}

/* Serial product at x on a separate copy of the model. */
 static void
serial(real *x, real *p, real *y, real *hv)
{
	ASL *a = asl;

	open_model(0, 0);
	eval_at(0, x);
	hvcomp(hv, p, n_obj ? 0 : -1, 0, y);
	ASL_free(&asl);
	asl = a;
	}

 static void
compare(int kase, real *x, real *p, real *y, real *hv)
{
	int i;
	real *r = vec(), d, t;

	serial(x, p, y, r);
	for(i = 0; i < n_var; ++i) {
		d = hv[i] - r[i];
		t = 1e-10*(1. + (r[i] < 0 ? -r[i] : r[i]));
		if (d > t || d < -t || d != d) {
			printf("case %c: hv[%d] = %.17g, serial %.17g\n",
				kase, i, hv[i], r[i]);
			bad = 1;
			}
		}
	free(r);
	}

/* Cases p, P, y, Y: two products at x0 changing one argument. */
 static void
two_products(int kase)
{
	real *hv = vec(), *p = vec(), *y = (real*)Malloc(nc*sizeof(real));
	int no;

	open_model(nth, 0);
	no = n_obj ? 0 : -1;
	memcpy(p, Pa, nv*sizeof(real));
	memcpy(y, Ya, nc*sizeof(real));
	eval_at(0, Xa);
	hvcomp(hv, p, no, 0, y);
	if (kase == 'p')
		hvcomp(hv, Pb, no, 0, y);
	else if (kase == 'P') {
		memcpy(p, Pb, nv*sizeof(real));
		hvcomp(hv, p, no, 0, y);
		}
	else if (kase == 'y')
		hvcomp(hv, p, no, 0, Yb);
	else {
		memcpy(y, Yb, nc*sizeof(real));
		hvcomp(hv, p, no, 0, y);
		}
	compare(kase, Xa, kase == 'p' || kase == 'P' ? Pb : Pa,
		kase == 'p' || kase == 'P' ? Ya : Yb, hv);
	ASL_free(&asl);
	free(hv); free(p); free(y);
	}

/* Case i: hvinit and hvcomp, then again with new weights. */
 static void
init_twice(void)
{
	real *hv = vec();
	int no;

	open_model(nth, 256);
	no = n_obj ? 0 : -1;
	eval_at(0, Xa);
	hvinit(no, 0, Ya);
	hvcomp(hv, Pa, no, 0, Ya);
	hvinit(no, 0, Yb);
	hvcomp(hv, Pa, no, 0, Yb);
	compare('i', Xa, Pa, Yb, hv);
	ASL_free(&asl);
	free(hv);
	}

/* Case e: an explicit workspace moved from x0 to x1. */
 static void
workspace(void)
{
	EvalWorkspace *e;
	real *hv = vec();
	int no;

	open_model(nth, 0);
	no = n_obj ? 0 : -1;
	eval_at(0, Xa);
	hvinit_ew(asl->i.Ew0, no, 0, Ya);
	e = ewalloc();
	eval_at(e, Xa);
	eval_at(e, Xb);
	hvcomp_ew(e, hv, Pa, no, 0, Ya);
	compare('e', Xb, Pa, Ya, hv);
	/* e must still hold x1: a serial product there gives that of x1 */
	((ASL_pfgh*)asl)->P.hesvecth = 0;
	hvcomp_ew(e, hv, Pa, no, 0, Ya);
	compare('E', Xb, Pa, Ya, hv);
	ASL_free(&asl);
	free(hv);
	}

/* Cases g, G: more workers in the second call than in the first. */
 static void
grow(int kase)
{
	real *hv = vec();
	int no;

	open_model(2, kase == 'G' ? 256 : 0);
	no = n_obj ? 0 : -1;
	eval_at(0, Xa);
	if (kase == 'G')
		hvinit(no, 0, Ya);
	hvcomp(hv, Pa, no, 0, Ya);
	((ASL_pfgh*)asl)->P.hesvecth = nth;
	if (kase == 'G')
		hvinit(no, 0, Ya);
	hvcomp(hv, Pa, no, 0, Ya);
	compare(kase, Xa, Pa, Ya, hv);
	ASL_free(&asl);	/* a double free aborts here */
	free(hv);
	}

/* Points from the model's start point (x0, and x1 near it), */
/* directions and weights. */
 static void
setup(void)
{
	int i;
	real t;

	Xa = vec(); Xb = vec(); Pa = vec(); Pb = vec();
	Ya = (real*)Malloc(nc*sizeof(real));
	Yb = (real*)Malloc(nc*sizeof(real));
	for(i = 0; i < nv; ++i) {
		Xa[i] = X0 ? X0[i] : 0.5;
		t = 0.01*(1. + (Xa[i] < 0. ? -Xa[i] : Xa[i]));
		Xb[i] = Xa[i] + (i & 1 ? -t : t);
		if (Xb[i] > LUv[2*i+1] || Xb[i] < LUv[2*i])
			Xb[i] = Xa[i];
		Pa[i] = 1. + 0.5*(i % 3);
		Pb[i] = (i & 1) ? 0.5 : -1.;
		}
	for(i = 0; i < nc; ++i) {
		Ya[i] = 1. + 0.25*(i % 4);
		Yb[i] = -3.*Ya[i];
		}
	}

 int
main(int argc, char **argv)
{
	static char cases[] = "pPyYiegG";
	char *s;

	if (argc < 2 || argc > 3) {
		fprintf(stderr, "usage: hvthreads stub [nthreads]\n");
		return 2;
		}
	stub = argv[1];
	if (argc > 2)
		nth = atoi(argv[2]);
	open_model(0, 0);
	if (!n_con || ((ASL_pfgh*)asl)->P.nran < 2) {
		printf("nothing to check: %d constraints, %d ranges\n",
			n_con, ((ASL_pfgh*)asl)->P.nran);
		return 4;
		}
	nv = n_var;
	nc = n_con;
	setup();
	ASL_free(&asl);
	setvbuf(stdout, 0, _IONBF, 0);
	if (setjmp(evalerr.jb)) {
		printf("evaluation error: nothing compared\n");
		return 4;
		}
	for(s = cases; *s; ++s) {
		fprintf(stderr, "case %c\n", *s);
		if (*s == 'p' || *s == 'P' || *s == 'y' || *s == 'Y')
			two_products(*s);
		else if (*s == 'i')
			init_twice();
		else if (*s == 'e')
			workspace();
		else
			grow(*s);
		}
	printf("hvthreads: %d threads, %s\n", nth, bad ? "MISMATCH" : "ok");
	return bad ? 3 : 0;
	}

/* Hessian-vector products of solvers2 with helper threads (hesvecth),
 * compared with serial products.
 *
 * usage: hvthreads stub [nthreads [ihd_limit [c]]]
 * Each case reads the model afresh (pfgh_read with ihd_limit, default
 * 100: every range then has a stored Hessian; with 12, the library
 * default, or 1, larger ranges have none; with 0 products go through
 * hvp0comp; c: read with ASL_cc_simplify, so that mpec_adjust adds
 * variables after c_vars and o_vars), sets hesvecth to nthreads
 * (default 4) and makes a short sequence of calls; the result of the
 * last call is compared with hvcomp on a separate copy with hesvecth 0
 * at the same point, direction and weights.  With threads, sph_opts 512
 * is set, so that the small fixtures are threaded too (the library keeps
 * products of little work serial), except in case t.
 *   n      one product, also for models with fewer than two ranges or
 *          none (the only case run for them; with nthreads < 2 only n
 *          and f run, and no call may use threads);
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
 *          ASL_free must then release everything once;
 *   h      nthreads, then 2 (fewer workers); u nthreads, 2, then
 *          nthreads again on the same per-thread arrays (new slices);
 *   x      hvcomp, a new x, hvcomp again (no hvinit);
 *   z      one product with threads, then a serial one at a new x in
 *          the same workspace (scratch the threads must leave clean);
 *   t      one product without sph_opts 512 (serial or threaded as the
 *          library decides from the size of the model);
 *   s      one product with variable and constraint scaling (varscale,
 *          conscale; the serial copy is scaled alike);
 *   v      one product with objective weights ow and nobj -1 (as n
 *          for models without objectives); W the same after threaded
 *          hvinit with those weights (sph_opts 256);
 *   q      suf_sos after a threaded product, then another one: for
 *          models whose piecewise-linear terms AMPL wrote as SOS2 sets
 *          (plsos1), suf_sos removes their variables and constraints,
 *          so n_var and n_con are lower in the second product (the
 *          serial copy calls suf_sos before its product); otherwise as n.
 *          Its removed constraints have no groups, so slices of the old
 *          sizes only read past the arrays: ASan finds that, not the
 *          comparison;
 *   o      one product called from inside an OpenMP parallel region:
 *          with nested parallelism off (set by the case), the product's own
 *          region has one thread, which must do every slice of the work;
 *   f, F   sph_opts 256: hvinit and hvcomp at x0 (f), then at x1 (F):
 *          the threads need the Hessians of funnels at this x;
 *   k      sph_opts 256: hvinit on an explicit workspace at x1 while
 *          the default one is at x0;
 *   w      sph_opts 256: the variable values in the workspace after
 *          hvinit with threads equal those after a serial hvinit.
 * x0 is the start point, x1 a point near it within the bounds.  The
 * result vectors start as NaN: an element a product leaves unwritten is
 * a mismatch.
 * Issues of ampl/asl: p, P, y, Y and i guard #69 (P and Y keep the
 * array and change its contents, which a check on pointers misses);
 * e, E and k #67; g, G and h #70.
 * When threads can be used (two ranges or more, each with a stored
 * Hessian, and a library built with OpenMP), every case but t, o and w must have taken the threaded path
 * (more than one thread used, thusedhv): cases p, P, h and u in the
 * product they compare, the others in their first product or hvinit.
 * At least one of the products without hvinit (cases n, h, u, x, z, s,
 * v) must have used threads.
 * Exit status: 3 on a mismatch, when threads were not used, or when they
 * were used with nthreads < 2 (cases n and f only); 4 when
 * nothing was compared (no constraints, or an evaluation error before
 * any mismatch).
 */
#include <string.h>
#include "asl_pfgh.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static ASL *asl;
static char *stub;
static int nth = 4, ihdlim = 100, bad, nv, nc;	/* nv, nc: n_var, n_con */
static int rflags;	/* pfgh_read flags (argument c: ASL_cc_simplify) */
static int threaded;	/* some case took the threaded path */
static int casethr;	/* so did the current case */
static int prodthreads;	/* so did a product without hvinit */
static real *Xa, *Xb, *Pa, *Pb, *Ya, *Yb;
static Jmp_buf evalerr;	/* derivative errors: nothing to compare */
#define HVT_NAN strtod("nan", (char**)0)
static int scaled;	/* case s: open_model scales the model */
static real *Ow;	/* case v: objective weights (n_obj) */
static int sosq;	/* case q: 1 declare the SOS suffixes, 2 also */
			/* call suf_sos after reading */
static SufDecl suftab[] = {	/* those suf_sos reads */
	{ "sos", 0, ASL_Sufkind_var },
	{ "sos", 0, ASL_Sufkind_con },
	{ "sosno", 0, ASL_Sufkind_var | ASL_Sufkind_real },
	{ "ref", 0, ASL_Sufkind_var | ASL_Sufkind_real },
	{ "sosref", 0, ASL_Sufkind_var | ASL_Sufkind_real },
	{ "priority", 0, ASL_Sufkind_var }
	};

 static void
scale_model(void)
{
	fint ie = 0;
	int i;

	for(i = 0; i < n_var; ++i)
		varscale(i, 1. + 0.5*(i % 3), &ie);
	for(i = 0; i < n_con; ++i)
		conscale(i, i & 1 ? -2. : 0.5, &ie);
	}

 static int
call_suf_sos(void)
{
	char *type;
	int copri[2], nnz, *pri, *beg, *ind;
	real *ref;

	copri[0] = copri[1] = 0;
	return suf_sos(0, &nnz, &type, &pri, copri, &beg, &ind, &ref);
	}

 static ASL*
open_model(int threads, int opts)
{
	FILE *nl;

	asl = ASL_alloc(ASL_read_pfgh);
	if (!(nl = jac0dim(stub, (fint)strlen(stub))))
		exit(2);
	ihd_limit = ihdlim;
	want_xpi0 = 1;	/* the start point */
	if (sosq)
		suf_declare(suftab, sizeof(suftab)/sizeof(SufDecl));
	if (pfgh_read(nl, ASL_return_read_err | rflags))
		exit(2);
	err_jmp1 = &evalerr;
	if (scaled)
		scale_model();
	if (sosq == 2)
		call_suf_sos();
	((ASL_pfgh*)asl)->P.hesvecth = threads;
	/* 512: threads also for products of little work */
	((ASL_pfgh*)asl)->P.sph_opts = threads ? opts | 512 : opts;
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
		printf("evaluation error: %s\n",
			bad ? "after a mismatch" : "nothing compared");
		exit(bad ? 3 : 4);
		}
	}

/* After the threaded calls of a case: whether the last product (or */
/* hvinit) used more than one thread. */
 static void
note_threads(void)
{
	if (((ASL_pfgh*)asl)->P.thusedhv > 1)
		threaded = casethr = 1;
	}

 static real*
vec(void)
{
	real *v = (real*)Malloc(nv*sizeof(real));
	int i;

	for(i = 0; i < nv; ++i)
		v[i] = HVT_NAN;
	return v;
	}

/* Serial product at x on a separate copy of the model. */
 static void
serial(real *x, real *p, real *y, real *hv)
{
	ASL *a = asl;

	open_model(0, 0);
	eval_at(0, x);
	hvcomp(hv, p, Ow ? -1 : n_obj ? 0 : -1, Ow, y);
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
	note_threads();
	/* p, P: the stored Hessians are still current, so the compared */
	/* product must use threads too.  y, Y: new weights make them */
	/* stale; the compared product stores them again when it may */
	/* (nhvprod >= ihdmin) and is then threaded, else serial, so its */
	/* threads are not required. */
	if (kase == 'p' || kase == 'P')
		casethr = 0;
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
	if (kase == 'p' || kase == 'P')
		note_threads();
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
	note_threads();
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
	note_threads();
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
	note_threads();
	compare(kase, Xa, Pa, Ya, hv);
	ASL_free(&asl);	/* a double free aborts here */
	free(hv);
	}

/* Cases n, h, u, x, z, t, s, v, o: products without hvinit; W with. */
 static void
products(int kase)
{
	real *hv = vec();
	int i, no;

	scaled = kase == 's';
	open_model(nth, kase == 'W' ? 256 : 0);
	if ((kase == 'v' || kase == 'W') && n_obj) {
		Ow = (real*)Malloc(n_obj*sizeof(real));
		for(i = 0; i < n_obj; ++i)
			Ow[i] = i & 1 ? -2. : 0.75;
		}
	if (kase == 't')
		((ASL_pfgh*)asl)->P.sph_opts &= ~512;
	no = Ow ? -1 : n_obj ? 0 : -1;
	eval_at(0, Xa);
	if (kase == 'W')
		hvinit(no, Ow, Ya);
#ifdef _OPENMP
	if (kase == 'o') {
		/* nesting off whatever OMP_NESTED says: with it on, the */
		/* product would get its own threads and the case would */
		/* not test a team smaller than the number of slices */
		int nested = omp_get_nested();

		omp_set_nested(0);
#pragma omp parallel num_threads(2)
		{
		if (omp_get_thread_num() == 0)
			hvcomp(hv, Pa, no, 0, Ya);
		}
		omp_set_nested(nested);
		}
	else
#endif
	hvcomp(hv, Pa, no, Ow, Ya);
	if (kase != 't' && kase != 'o') {
		note_threads();
		/* W ran hvinit first: not a product without hvinit */
		if (kase != 'W' && ((ASL_pfgh*)asl)->P.thusedhv > 1)
			prodthreads = 1;
		}
	if (kase == 'n' || kase == 't' || kase == 'o' || kase == 's'
	 || kase == 'v' || kase == 'W') {
		compare(kase, Xa, Pa, Ya, hv);
		goto done;
		}
	/* h, u: the compared products must use threads too.  x: a new x */
	/* makes the stored Hessians stale; the second product stores */
	/* them again when it may (nhvprod >= ihdmin), so its threads are */
	/* not required.  z: hesvecth 0, serial. */
	if (kase == 'h' || kase == 'u') {
		((ASL_pfgh*)asl)->P.hesvecth = 2;
		casethr = 0;
		}
	else {
		if (kase == 'z')
			((ASL_pfgh*)asl)->P.hesvecth = 0;
		eval_at(0, Xb);
		}
	hvcomp(hv, Pb, no, 0, Ya);
	if (kase == 'h' || kase == 'u')
		note_threads();
	if (kase == 'u') {
		casethr = 0;
		((ASL_pfgh*)asl)->P.hesvecth = nth;
		hvcomp(hv, Pb, no, 0, Ya);
		note_threads();
		}
	compare(kase, kase == 'h' || kase == 'u' ? Xa : Xb, Pb, Ya, hv);
 done:
	ASL_free(&asl);
	free(hv);
	if (Ow) {
		free(Ow);
		Ow = 0;
		}
	scaled = 0;
	}

/* Case q. */
 static void
sos_later(void)
{
	real *hv = vec();
	int no, sets;

	sosq = 1;
	open_model(nth, 0);
	no = n_obj ? 0 : -1;
	eval_at(0, Xa);
	hvcomp(hv, Pa, no, 0, Ya);
	note_threads();
	if ((sets = call_suf_sos())) {
		/* arrays of the new lengths: ASan then reports reads or */
		/* writes beyond them (sizes kept from the first product) */
		real *h = (real*)Malloc(n_var*sizeof(real));
		real *p = (real*)Malloc(n_var*sizeof(real));
		real *y = (real*)Malloc(n_con*sizeof(real));
		int i;

		for(i = 0; i < n_var; ++i)
			h[i] = HVT_NAN;

		memcpy(p, Pa, n_var*sizeof(real));
		memcpy(y, Ya, n_con*sizeof(real));
		eval_at(0, Xa);
		hvcomp(h, p, no, 0, y);
		note_threads();
		memcpy(hv, h, n_var*sizeof(real));
		free(h); free(p); free(y);
		sosq = 2;
		}
	else
		sosq = 0;
	compare('q', Xa, Pa, Ya, hv);
	sosq = 0;
	ASL_free(&asl);
	free(hv);
	}

/* Cases f, F, k: hvinit with threads (sph_opts 256). */
 static void
inits(int kase)
{
	EvalWorkspace *e = 0;
	real *hv = vec();
	int no;

	open_model(nth, 256);
	no = n_obj ? 0 : -1;
	eval_at(0, Xa);
	if (kase == 'k') {
		hvinit_ew(asl->i.Ew0, no, 0, Ya);
		e = ewalloc();
		eval_at(e, Xb);
		}
	else if (kase == 'F') {
		hvinit(no, 0, Ya);
		hvcomp(hv, Pa, no, 0, Ya);
		eval_at(0, Xb);
		}
	hvinit_ew(e ? e : asl->i.Ew0, no, 0, Ya);
	note_threads();	/* hvinit's threads: hvcomp resets thusedhv */
	hvcomp_ew(e ? e : asl->i.Ew0, hv, Pa, no, 0, Ya);
	note_threads();
	compare(kase, kase == 'f' ? Xa : Xb, Pa, Ya, hv);
	ASL_free(&asl);
	free(hv);
	}

/* The variable values of the default workspace after hvinit at x0. */
 static real*
values_after_hvinit(int threads, int *nvals)
{
	Varval *V;
	int i, n, no;
	real *r = vec();

	open_model(threads, 256);
	no = n_obj ? 0 : -1;
	eval_at(0, Xa);
	hvinit(no, 0, Ya);
	if (threads)
		note_threads();
	/* only the first nlv cells hold variable values (xknown copies */
	/* the nonlinear variables alone) */
	n = nlvc > nlvo ? nlvc : nlvo;
	V = (Varval*)asl->i.Ew0->w;
	for(i = 0; i < n; ++i)
		r[i] = V[i].O;
	*nvals = n;
	ASL_free(&asl);
	return r;
	}

/* Case w. */
 static void
values(void)
{
	int i, n;
	real *a = values_after_hvinit(0, &n), *b = values_after_hvinit(nth, &n);

	for(i = 0; i < n; ++i)
		if (a[i] != b[i]) {
			printf("case w: value %d = %.17g, serial %.17g\n",
				i, b[i], a[i]);
			bad = 1;
			}
	free(a);
	free(b);
	}

/* Whether every group of ranges has a stored Hessian. */
 static int
all_stored(void)
{
	Ihinfo *ihi;

	for(ihi = ((ASL_pfgh*)asl)->P.ihi1; ihi && ihi->r; ihi = ihi->next)
		if (!ihi->r->hest)
			return 0;
	return 1;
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
	static char all[] = "npPyYiegGhuxztsvWqofFkw";
	char *cases = all, *s;
	int expect;

	if (argc < 2 || argc > 5) {
		fprintf(stderr, "usage: hvthreads stub [nthreads [ihd_limit [c]]]\n");
		return 2;
		}
	stub = argv[1];
	if (argc > 2)
		nth = atoi(argv[2]);
	if (argc > 3)
		ihdlim = atoi(argv[3]);
	if (argc > 4 && *argv[4] == 'c')
		rflags = ASL_cc_simplify;
#ifdef _OPENMP
	/* With OMP_DYNAMIC true, a runtime (libgomp) may give a parallel */
	/* region fewer threads than asked for; the checks that the */
	/* threads ran would then fail although the products are right. */
	omp_set_dynamic(0);
#endif
	open_model(0, 0);
	if (!n_con) {
		printf("nothing to check: no constraints\n");
		return 4;
		}
	if (((ASL_pfgh*)asl)->P.nran < 2)
		cases = "n";
	/* nthreads < 2, also negative: products and threaded-hvinit */
	/* requests must stay serial (a negative hesvecth once became */
	/* one thread per range) */
	if (nth < 2)
		cases = "nf";
	/* threads are expected when they can take two ranges or more and */
	/* the library has helper threads: ASL_helper_threads is 0 when */
	/* ALLOW_OPENMP is set but the compiler has no OpenMP (AppleClang */
	/* without -fopenmp), and this test is compiled the same way */
	expect = ASL_helper_threads(nth) > 1 && ihdlim > 0
		&& ((ASL_pfgh*)asl)->P.nran >= 2
		&& all_stored();	/* ihd_limit 0: no stored Hessians */
	nv = n_var;
	nc = n_con;
	setup();
	ASL_free(&asl);
	setvbuf(stdout, 0, _IONBF, 0);
	if (setjmp(evalerr.jb)) {
		printf("evaluation error: %s\n",
			bad ? "after a mismatch" : "nothing compared");
		return bad ? 3 : 4;
		}
	for(s = cases; *s; ++s) {
		fprintf(stderr, "case %c\n", *s);
		casethr = 0;
		if (*s == 'p' || *s == 'P' || *s == 'y' || *s == 'Y')
			two_products(*s);
		else if (*s == 'i')
			init_twice();
		else if (*s == 'e')
			workspace();
		else if (*s == 'g' || *s == 'G')
			grow(*s);
		else if (*s == 'f' || *s == 'F' || *s == 'k')
			inits(*s);
		else if (*s == 'w')
			values();
		else if (*s == 'q')
			sos_later();
		else
			products(*s);
		/* every case but t (the library decides), o (one thread) */
		/* and w (only hvinit, whose chunks are handed out as threads */
		/* ask: under load thread 0 may take them all) must have */
		/* used threads when they are expected */
		if (expect && !casethr && !strchr("tow", *s)) {
			printf("case %c: threads were not used\n", *s);
			bad = 1;
			}
		}
	if (expect && !threaded) {
		printf("threads were not used\n");
		bad = 1;
		}
	else if (nth < 2 && threaded) {
		printf("threads were used with hesvecth %d\n", nth);
		bad = 1;
		}
	else if (expect && !prodthreads) {
		printf("threads were used by hvinit only, not by a product\n");
		bad = 1;
		}
	printf("hvthreads: %d threads, ihd_limit %d, %s\n", nth, ihdlim,
		bad ? "MISMATCH" : "ok");
	return bad ? 3 : 0;
	}

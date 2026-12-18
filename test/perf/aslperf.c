/* aslperf: time repeated ASL evaluations and report memory.
 *
 * usage: aslperf stub reader ops [batches [min_ms [threads]]]
 *   reader  fg, fgh or pfgh (solvers2: fg and pfgh)
 *   ops     letters, each timed separately:
 *     r  read: ASL_alloc, jac0dim, reader, ASL_free (3 times; min)
 *     o  objval at a new point each call (two points alternate)
 *     g  objgrd at a new point each call (includes the value)
 *     c  conval at a new point each call
 *     j  jacval at a new point each call (includes the values)
 *     h  (pfgh) hvinit at a point after the values and gradients there,
 *        timed once per batch; then (fgh, pfgh) hvcomp per call with
 *        alternating directions; then (pfgh, ihd_limit > 0) a CHECK
 *        line: the product with stored Hessians against ihd_limit 0
 *     s  sphsetup once, then sphes per call (pfgh only)
 *     S  sphsetup (pfgh): a fresh setup, timed once per batch
 *     i  conival of every constraint at a new point
 *     d  congrd of every constraint (congrd_mode 1) at a new point
 *     x  objval, conval, objgrd, jacval at the point evaluated last:
 *        every call should find its result cached
 *     w  objval, conval with want_deriv 0, then objgrd, jacval at the
 *        same new point
 *     I  (pfgh) an Ipopt-like iteration: xknown at a new point, objval,
 *        conval, objgrd, jacval, then sphes(-1, ow, y) with ow and y
 *        alternating (y with zeros)
 *     K  (fgh, pfgh) a Knitro-like iteration: xknowne at a new point,
 *        objval, conval, objgrd, jacval, then with want_deriv 2 four
 *        hvcompe(-1, ow, y) (solvers fgh: hvcomp) with ow and y
 *        alternating (y with zeros)
 *   batches  timed batches per op after the warm-up (7)
 *   min_ms   a batch repeats the call until it takes at least this (50)
 *   threads  hesvecth for h and K (solvers2 pfgh; 0 = serial)
 * env ASLPERF_IHD: ihd_limit before pfgh_read.
 * env ASLPERF_SPHES_THREADS: hesevalth and hessetupth (solvers2 pfgh):
 *   threaded sphes (s, I) and sphsetup (S); default 0, serial.
 * env ASLPERF_SPH_OPTS: sph_opts (solvers2 pfgh), e.g. 256 for a
 *   threaded hvinit.
 * env ASLPERF_REPS: calls per batch for some ops instead of calibrating,
 *   e.g. "o=64,h=8" (letter=count, comma separated), so that two builds
 *   can time the same number of calls.
 * The driver rejects a reader the library does not implement and an op
 * the reader does not support (exit status 2).
 *
 * Output: key=value lines (PERF, MEM, OP, CHECK, DONE), one per phase
 * or op, for a runner to parse; test/perf/README.md documents every
 * key.  Per op: calls per batch, min, median and max microseconds per
 * call over the batches, CPU/wall ratio, the sum of the error counts of
 * the timed calls and a checksum of one more call's result at the start
 * point.  Memory: process peaks (they only grow) and live heap after
 * read and at the end, in MB; asl_m1_bytes is the library's own count
 * of M1alloc bytes (tot_M1z_bytes), exact.
 *
 * Design (what a reader of the numbers relies on):
 * - One process measures one library, reader and model.  Process peaks
 *   only grow, and the library keeps state between calls (the last
 *   point, Hessian structures), so a second model or reader in the same
 *   process would change both.  A runner starts one process per case
 *   and interleaves the builds; times are compared only between two
 *   builds of the same case (library, reader, model, op, threads), not
 *   between readers or libraries, which do different work.
 * - Calls alternate two points x0 and x1 (and two directions and sets
 *   of weights).  ASL keeps the results at the last point, so a call
 *   that repeats it would time a lookup; the alternation runs on across
 *   batches, so that also one call per batch computes.  Op x times the
 *   reuse on purpose: every call is at x0.
 * - Calibration: the calls per batch double from 1 until a batch takes
 *   min_ms, so that the clock's resolution and the loop are small
 *   against a batch.  These batches are the warm-up (page faults, work
 *   arrays allocated at the first call).  ASLPERF_REPS replaces them, so
 *   that two builds can time the same calls.
 * - Per op the minimum over the batches is the least disturbed time;
 *   the median and maximum show how noisy the machine was.
 * - The checksum comes from one more, untimed call at x0: a build that
 *   is faster but computes something else shows a different checksum.
 */
#include <stdlib.h>
#include <string.h>
#include "asl_pfgh.h"
#include "perfmeter.h"

#define MAXB 64
#define NHV 4	/* hvcompe calls per K iteration */

#ifdef ASLPERF_ASL2
#define HVCOMPE(hv,v,no,ow,yy,ne) asl->p.Hvcompe(asl->i.Ew0,hv,v,no,ow,yy,ne)
#else
#define HVCOMPE(hv,v,no,ow,yy,ne) (*asl->p.Hvcompe)(asl,hv,v,no,ow,yy,ne)
#endif

static char *stub;
static int rdcode, nbatch = 7, threads, sphth, sph_opts;
static long ncall;	/* calls since prepare_op: alternates the point */
static long nerr_sum;	/* sum of *nerror over the timed calls */
static double min_s = 0.05;
static real *x0, *x1, *y, *ya, *ow0, *ow1, *w, *g2, *p0, *p1;
static size_t wn;	/* length of w and g2 */
static size_t *rowstart;	/* d: offset of each row's gradient in w */
static fint ne, ne1, sph_nz;	/* sph_nz: sphsetup's count */

/* &ne1 cleared: for ops of several calls, which add ne1 to ne */
#define NE (ne1 = 0, &ne1)

 static int
reader_code(const char *s)
{
	if (!strcmp(s, "fg")) return ASL_read_fg;
#ifndef ASLPERF_ASL2	/* solvers2 declares but does not define fgh_read */
	if (!strcmp(s, "fgh")) return ASL_read_fgh;
#endif
	/* pfg is left out: solvers installs no evaluators for it, and */
	/* solvers2 does not define pfg_read */
	if (!strcmp(s, "pfgh")) return ASL_read_pfgh;
	fprintf(stderr, "reader %s not supported\n", s);
	exit(2);
	return 0;
	}

/* exit 2 if an op of ops needs what the reader lacks: h and K need */
/* Hessians (fgh, pfgh); s, S and I sphsetup, which needs pfgh_read in */
/* both libraries */
 static void
check_ops(const char *ops)
{
	if ((strpbrk(ops, "hK") && rdcode == ASL_read_fg)
	 || (strpbrk(ops, "sSI") && rdcode != ASL_read_pfgh)) {
		fprintf(stderr, "ops %s not supported with this reader\n", ops);
		exit(2);
		}
	}

 static ASL *
read_model(void)
{
	ASL *asl = ASL_alloc(rdcode);
	FILE *nl = jac0dim(stub, (fint)strlen(stub));
	if (!nl)
		exit(2);
	want_xpi0 = 1;
	if (getenv("ASLPERF_IHD"))	/* ihd_limit for pfgh (default 12) */
		ihd_limit = atoi(getenv("ASLPERF_IHD"));
	switch(rdcode) {
	  case ASL_read_fg:   fg_read(nl, 0);   break;
#ifndef ASLPERF_ASL2
	  case ASL_read_fgh:  fgh_read(nl, 0);  break;
#endif
	  default:            pfgh_read(nl, 0);
	  }
	return asl;
	}

/* " key=MB" with one decimal; -1 (not -0.0) where there is no value */
 static void
print_mb(const char *key, double bytes)
{
	if (bytes < 0)
		printf(" %s=-1", key);
	else
		printf(" %s=%.1f", key, bytes/1048576.);
	}

/* MEM line; only between ops, never in a timed section: the heap walk */
/* takes milliseconds on large models */
 static void
print_mem(ASL *asl, const char *phase)
{
	PerfMem m;
	perf_mem(&m, 1);
	printf("MEM phase=%s", phase);
	print_mb("peak_rss_mb", m.peak_rss);
	print_mb("peak_commit_mb", m.peak_commit);
	print_mb("private_mb", m.cur_private);
	print_mb("heap_live_mb", m.heap_live);
	/* exact: a double holds byte counts up to 2^53 */
	printf(" asl_m1_bytes=%.0f\n",
		asl ? (double)asl->i.tot_M1z_bytes : -1.);
	}

/* Multipliers and objective weights of the Hessian ops: y, ow0 at even */
/* calls, ya (every third zero, as in a solver's active set), ow1 at */
/* odd calls (I, K); objective 0 only. Offsets of the rows in w (d). */
 static void
make_weights(ASL *asl)
{
	int i, no = n_obj > 0 ? n_obj : 1;
	cgrad *cg;
	ya = (real*)Malloc((2*(size_t)no + n_con + 1)*sizeof(real));
	ow0 = ya + n_con; ow1 = ow0 + no;
	for(i = 0; i < n_con; ++i)
		ya[i] = (i % 3) ? -0.5 - 0.25*(i % 4) : 0.;
	for(i = 0; i < no; ++i)
		ow0[i] = ow1[i] = 0.;
	ow0[0] = 1.; ow1[0] = 0.5;
	rowstart = (size_t*)Malloc(((size_t)n_con + 1)*sizeof(size_t));
	rowstart[0] = 0;
	for(i = 0; i < n_con; ++i) {
		rowstart[i+1] = rowstart[i];
		for(cg = Cgrad[i]; cg; cg = cg->next)
			++rowstart[i+1];
		}
	}

/* x0: the start point (or 0.1) within the bounds; x1 a nearby point */
 static void
make_points(ASL *asl)
{
	int i, nv = n_var;
	real L, U, d;
	x0 = (real*)Malloc((4*(size_t)nv + n_con + 1)*sizeof(real));
	x1 = x0 + nv; p0 = x1 + nv; p1 = p0 + nv; y = p1 + nv;
	wn = (size_t)nv > (size_t)n_con ? nv : n_con;
	if ((size_t)nzc > wn)
		wn = nzc;
	w = (real*)Malloc(++wn*sizeof(real));
	g2 = (real*)Malloc(wn*sizeof(real));
	for(i = 0; i < nv; ++i) {
		L = Uvx ? LUv[i] : LUv[2*i];
		U = Uvx ? Uvx[i] : LUv[2*i+1];
		x0[i] = X0 ? X0[i] : 0.1;
		if (x0[i] > U) x0[i] = U;
		if (x0[i] < L) x0[i] = L;
		d = 1e-3*(1. + (x0[i] < 0 ? -x0[i] : x0[i]));
		x1[i] = x0[i] + ((i & 1) ? -d : d);
		if (x1[i] > U || x1[i] < L)
			x1[i] = x0[i] - (x1[i] - x0[i]);
		if (x1[i] > U || x1[i] < L)	/* fixed or very narrow */
			x1[i] = x0[i];
		p0[i] = 1. + 0.5*(i % 3);
		p1[i] = (i & 1) ? 0.5 : -1.;
		}
	for(i = 0; i < n_con; ++i)
		y[i] = 1. + 0.25*(i % 4);
	make_weights(asl);
	}

/* objval, conval (into g2), objgrd, jacval at x, those the model has; */
/* the last result goes to w: the Jacobian, or without constraints the */
/* gradient.  Error counts add to ne. */
 static void
first_order(ASL *asl, real *x, int vd)
{
	if (n_obj) {
		want_deriv = vd;
		objval(0, x, NE); ne += ne1;
		}
	if (n_con) {
		want_deriv = vd;
		conval(x, g2, NE); ne += ne1;
		}
	want_deriv = 1;
	if (n_obj) {
		objgrd(0, x, n_con ? g2 : w, NE); ne += ne1;
		}
	if (n_con) {
		jacval(x, w, NE); ne += ne1;
		}
	}

/* one Knitro-like iteration at x with weights ow, yy: the evaluations, */
/* then NHV products with want_deriv 2 (Knitro's Hessian callback) */
 static void
knitro_iter(ASL *asl, real *x, real *ow, real *yy)
{
	int m;
	real *v;
	xknowne(x, NE); ne += ne1;
	first_order(asl, x, 1);
	want_deriv = want_derivs = 2;
	xknowne(x, NE); ne += ne1;
	for(m = 0; m < NHV; ++m) {
		v = (m & 1) ? p1 : p0;
		if (rdcode == ASL_read_fgh)	/* solvers fgh: no hvcompe */
			hvcomp(w, v, -1, n_obj ? ow : 0, yy);
		else {
			HVCOMPE(w, v, -1, n_obj ? ow : 0, yy, NE);
			ne += ne1;
			}
		}
	want_deriv = want_derivs = 1;
	}

/* ops of one call per constraint: i (values into w), d (gradients, */
/* congrd_mode 1, row i at w + rowstart[i]) */
 static void
per_row(ASL *asl, int op, real *x)
{
	int i;
	if (op == 'i')
		for(i = 0; i < n_con; ++i) {
			w[i] = conival(i, x, NE); ne += ne1;
			}
	else
		for(i = 0; i < n_con; ++i) {
			congrd(i, x, w + rowstart[i], NE); ne += ne1;
			}
	}

/* one call of op number k: odd k at x1 (direction p1, weights ya and */
/* ow1), even k at x0 (p0, y, ow0); returns the objective value for o, */
/* else 0.  x stays at x0 by intent: it times the reuse of the results */
/* at the last point.  h keeps the point of hvinit and alternates only */
/* the direction: hvcomp works at the point of the last hvinit. */
 static real
call_op(ASL *asl, int op, long k)
{
	real *x = (k & 1) ? x1 : x0, f = 0.;
	real *ow = (k & 1) ? ow1 : ow0, *yy = (k & 1) ? ya : y;
	int no = n_obj ? 0 : -1;
	ne = 0;
	switch(op) {
	  case 'o': f = objval(0, x, &ne); break;
	  case 'g': objgrd(0, x, w, &ne); break;
	  case 'c': conval(x, w, &ne); break;
	  case 'j': jacval(x, w, &ne); break;
	  case 'h': hvcomp(w, (k & 1) ? p1 : p0, no, 0, y); break;
	  case 's': sphes(w, no, 0, y); break;
	  case 'i': case 'd': per_row(asl, op, x); break;
	  case 'x': first_order(asl, x0, 1); break;
	  case 'w': first_order(asl, x, 0); break;
	  case 'I':
		xknown(x);
		first_order(asl, x, 1);
		sphes(w, -1, n_obj ? ow : 0, yy);
		break;
	  case 'K': knitro_iter(asl, x, ow, yy); break;
	  }
	return f;
	}

/* Untimed call at the start point (and first direction) after the */
/* timed batches; returns sum (1 + i mod 8) r[i] over the result r */
/* (the objective value for o), so that builds can be compared. */
 static double
checksum(ASL *asl, int op)
{
	double s = 0.;
	size_t i, n;
	real f = call_op(asl, op, 0);
	switch(op) {
	  case 'o': return f;
	  case 'g': case 'h': case 'K': n = n_var; break;
	  case 'c': case 'i': n = n_con; break;
	  case 'j': case 'd': n = nzc; break;
	  case 'x': case 'w': n = n_con ? nzc : n_var; break;
	  default:  n = sph_nz;	/* s, I */
	  }
	for(i = 0; i < n; ++i)
		s += (1. + (double)(i & 7)) * w[i];
	return s;
	}

/* Values and gradients at x, untimed: a solver has them before it */
/* asks for the Hessian, so hvinit then finds them current and does */
/* not compute them (it would in xpsg_check otherwise). */
 static void
eval_at(ASL *asl, real *x)
{
	xknown(x);
	if (n_obj) {
		objval(0, x, &ne);
		objgrd(0, x, w, &ne);
		}
	if (n_con) {
		conval(x, w, &ne);
		jacval(x, w, &ne);
		}
	}

/* sphsetup(nobj, ow, 1, 1); w grows to its count */
 static void
setup_sphes(ASL *asl, int nobj, int ow)
{
	fint nz = sph_nz = sphsetup(nobj, ow, 1, 1);
	if ((size_t)nz >= wn) {
		w = (real*)Realloc(w, (wn = nz + 1)*sizeof(real));
		g2 = (real*)Realloc(g2, wn*sizeof(real));
		}
	}

/* state an op needs before its calls; not timed.  The calls then */
/* start at x1 (ncall odd) so that no call repeats the last point; */
/* x starts at x0, evaluated here. */
 static void
prepare_op(ASL *asl, int op)
{
	int no = n_obj ? 0 : -1;
	eval_at(asl, x0);
	if (op == 's')
		setup_sphes(asl, no, 0);
	else if (op == 'I')
		setup_sphes(asl, -1, n_obj ? 1 : 0);
	if (op == 'h' || op == 's')
		hvinit(no, 0, y);
	asl->i.congrd_mode = op == 'd';
	xunknown();
	ncall = 0;
	}

/* reps calls; ncall runs on across batches, so that consecutive calls */
/* alternate the point also when reps is 1 or odd */
 static double
batch(ASL *asl, int op, long reps)
{
	long k;
	double t = perf_wall();
	for(k = 0; k < reps; ++k) {
		call_op(asl, op, ++ncall);
		nerr_sum += ne;
		}
	return perf_wall() - t;
	}

/* calls per batch for op from ASLPERF_REPS ("o=64,h=8"), 0 if not set */
 static long
fixed_reps(int op)
{
	const char *s = getenv("ASLPERF_REPS");
	long r;
	while(s && *s) {
		if (s[0] == op && s[1] == '=')
			return (r = atol(s + 2)) > 0 ? r : 0;
		if ((s = strchr(s, ',')))
			++s;
		}
	return 0;
	}

 static int
cmpd(const void *a, const void *b)
{
	double x = *(const double*)a, z = *(const double*)b;
	return x < z ? -1 : x > z;
	}

/* calibrate reps (warm-up; capped at 2^30 calls for ops too fast to */
/* reach min_ms), then nbatch batches; print one OP line.  CPU time is */
/* taken over all timed batches together: its resolution is coarse */
/* (about 15.6 ms on Windows). */
 static void
time_op(ASL *asl, int op, const char *name)
{
	long reps = fixed_reps(op);
	double t[MAXB], c0, c1, w0, w1, cs;
	int b;
	prepare_op(asl, op);
	if (reps)
		batch(asl, op, reps);	/* warm-up */
	else
		for(reps = 1; batch(asl, op, reps) < min_s
				&& reps < (1L << 30); reps *= 2);
	nerr_sum = 0;
	c0 = perf_cpu(); w0 = perf_wall();
	for(b = 0; b < nbatch; ++b)
		t[b] = batch(asl, op, reps) / reps;
	c1 = perf_cpu(); w1 = perf_wall();
	cs = checksum(asl, op);
	asl->i.congrd_mode = 0;
	xunknown();	/* I and K leave their last point known */
	qsort(t, nbatch, sizeof(double), cmpd);
	printf("OP op=%s reps=%ld batches=%d min_us=%.3f med_us=%.3f "
		"max_us=%.3f cpu_per_wall=%.2f nerror=%ld checksum=%.15g\n",
		name, reps, nbatch, 1e6*t[0], 1e6*t[nbatch/2], 1e6*t[nbatch-1],
		/* -1 when the timed batches took no measurable wall time */
		/* (one call of a tiny fixture in a smoke test), not NaN */
		w1 > w0 ? (c1 - c0)/(w1 - w0) : -1., nerr_sum, cs);
	}

/* OP line of an op timed once per batch (t: seconds, sorted here) */
 static void
print_once(const char *name, double *t)
{
	qsort(t, nbatch, sizeof(double), cmpd);
	printf("OP op=%s reps=1 batches=%d min_us=%.3f med_us=%.3f "
		"max_us=%.3f", name, nbatch, 1e6*t[0], 1e6*t[nbatch/2],
		1e6*t[nbatch-1]);
	}

/* hvinit per point (pfgh): timed alone, nbatch times at alternating */
/* points, each after the values and gradients there (eval_at) */
 static void
time_hvinit(ASL *asl)
{
	int b, no = n_obj ? 0 : -1;
	double t[MAXB], s;
	for(b = 0; b < nbatch; ++b) {
		eval_at(asl, (b & 1) ? x0 : x1);	/* the ops before end at x0 */
		s = perf_wall();
		hvinit(no, 0, y);
		t[b] = perf_wall() - s;
		xunknown();
		}
	print_once("hvinit", t);
	printf("\n");
	}

/* sphsetup (pfgh): a fresh setup per batch.  A setup with other */
/* arguments (uptri 0) comes first, untimed, so that the timed one */
/* cannot reuse the last one and rebuilds the structure. */
 static void
time_sphsetup(ASL *asl)
{
	int b, no = n_obj ? 0 : -1;
	double t[MAXB], s;
	fint nz = 0;
	for(b = 0; b < nbatch; ++b) {
		sphsetup(no, 0, 1, 0);
		s = perf_wall();
		nz = sphsetup(no, 0, 1, 1);
		t[b] = perf_wall() - s;
		}
	print_once("sphsetup", t);
	printf(" sph_nz=%ld\n", (long)nz);
	}

/* hvcomp at x0, direction p0, into w after hvinit with ihd_limit ihd */
 static void
product_at(ASL *asl, int ihd)
{
	int lim = ihd_limit, no = n_obj ? 0 : -1;
	eval_at(asl, x0);
	ihd_limit = ihd;
	hvinit(no, 0, y);
	ihd_limit = lim;
	hvcomp(w, p0, no, 0, y);
	}

/* CHECK (pfgh, ihd_limit > 0): the product with the stored Hessians of */
/* the small ranges against the one without (ihd_limit 0, hvp0comp), in */
/* one process: two paths that must agree.  rdiff = max |a - b| over */
/* max(1, max |a|). */
 static void
check_ihd0(ASL *asl)
{
	int i, lim = ihd_limit, no = n_obj ? 0 : -1;
	double d = 0., m = 1., s0 = 0., s1 = 0., q;
	product_at(asl, lim);
	memcpy(g2, w, n_var*sizeof(real));
	product_at(asl, 0);
	for(i = 0; i < n_var; ++i) {
		q = 1. + (double)(i & 7);
		s0 += q*g2[i]; s1 += q*w[i];
		if ((q = g2[i] < 0 ? -g2[i] : g2[i]) > m) m = q;
		if ((q = g2[i] - w[i]) < 0) q = -q;
		if (q > d) d = q;
		}
	hvinit(no, 0, y);	/* back to the stored Hessians */
	xunknown();
	printf("CHECK name=hvcomp_ihd0 ihd=%d stored=%.15g ihd0=%.15g "
		"rdiff=%.3g\n", lim, s0, s1, d/m);
	}

/* r: three complete reads, the fastest one reported.  It runs after */
/* MEM phase=end, so that the extra reads do not change the memory */
/* reported for the model read once. */
 static void
time_read(void)
{
	double t, best = 1e30, c = perf_cpu();
	ASL *asl;
	int i;
	for(i = 0; i < 3; ++i) {
		t = perf_wall();
		asl = read_model();
		ASL_free(&asl);
		t = perf_wall() - t;
		if (t < best) best = t;
		}
	printf("OP op=read reps=1 batches=3 min_us=%.1f cpu_s=%.3f\n",
		1e6*best, perf_cpu() - c);
	}

/* solvers2 pfgh: threads for Hessian-vector products; from the */
/* environment threads for sphes and sphsetup, and sph_opts.  Elsewhere */
/* they are ignored and set to 0, so that PERF shows what is in effect. */
 static void
set_threads(ASL *asl)
{
#ifdef ASLPERF_ASL2
	ASL_pfgh *a = (ASL_pfgh*)asl;
	if (rdcode == ASL_read_pfgh) {
		a->P.hesvecth = threads;
		if (getenv("ASLPERF_SPHES_THREADS"))
			sphth = atoi(getenv("ASLPERF_SPHES_THREADS"));
		a->P.hesevalth = a->P.hessetupth = sphth;
		if (getenv("ASLPERF_SPH_OPTS"))
			a->P.sph_opts = atoi(getenv("ASLPERF_SPH_OPTS"));
		sph_opts = a->P.sph_opts;
		return;
		}
#endif
	if (threads)
		fprintf(stderr, "threads ignored: solvers2 pfgh only\n");
	threads = 0;
	}

/* whether op has what it evaluates: an objective, constraints */
 static int
op_applies(ASL *asl, int op)
{
	switch(op) {
	  case 'o': case 'g': return n_obj > 0;
	  case 'c': case 'j': case 'i': case 'd': return n_con > 0;
	  case 'x': case 'w': return n_obj > 0 || n_con > 0;
	  }
	return 1;
	}

/* time the ops in the order given; nm maps a letter to the name in */
/* the OP line ("o" "objval\0" ...).  r is left to main (after MEM */
/* end), S has its own timing, unknown letters and ops without what */
/* they evaluate are skipped. */
 static void
run_ops(ASL *asl, const char *ops)
{
	static const char *nm = "o" "objval\0g" "objgrd\0c" "conval\0"
		"j" "jacval\0h" "hvcomp\0s" "sphes\0i" "conival\0d" "congrd\0"
		"x" "cached\0w" "noderiv\0I" "ipopt\0K" "knitro";
	const char *s, *q;
	for(s = ops; *s; ++s) {
		if (*s == 'S') {
			time_sphsetup(asl);
			continue;
			}
		for(q = nm; *q && *q != *s; q += strlen(q) + 1);
		if (*s == 'r' || !*q || !op_applies(asl, *s))
			continue;
		if (*s == 'h' && rdcode == ASL_read_pfgh)
			time_hvinit(asl);
		time_op(asl, *s, q + 1);
		if (*s == 'h' && rdcode == ASL_read_pfgh && ihd_limit > 0)
			check_ihd0(asl);
		}
	}

 int
main(int argc, char **argv)
{
	ASL *asl;
	const char *ops;
	if (argc < 4) {
		fprintf(stderr, "usage: %s stub reader ops "
			"[batches [min_ms [threads]]]\n", argv[0]);
		return 2;
		}
	stub = argv[1];
	rdcode = reader_code(argv[2]);
	ops = argv[3];
	check_ops(ops);
	if (argc > 4 && (nbatch = atoi(argv[4])) > MAXB) nbatch = MAXB;
	if (nbatch < 1) nbatch = 1;
	if (argc > 5) min_s = atof(argv[5]) * 1e-3;
	if (argc > 6) threads = atoi(argv[6]);
	print_mem(0, "start");
	asl = read_model();
	set_threads(asl);
	printf("PERF platform=%s lib=%s reader=%s nvar=%d ncon=%d nobj=%d "
		"nzc=%ld threads=%d sph_opts=%d ihd=%d sphes_threads=%d\n",
		perf_platform(),
#ifdef ASLPERF_ASL2
		"asl2",
#else
		"asl",
#endif
		argv[2], n_var, n_con, n_obj, (long)nzc, threads, sph_opts,
		rdcode == ASL_read_pfgh ? (int)ihd_limit : -1, sphth);
	print_mem(asl, "read");
	make_points(asl);
	run_ops(asl, ops);
	print_mem(asl, "end");
	ASL_free(&asl);
	if (strchr(ops, 'r'))
		time_read();
	printf("DONE rc=0\n");
	return 0;
	}

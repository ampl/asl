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
 *        alternating directions
 *     s  sphsetup once, then sphes per call (pfgh only)
 *   batches  timed batches per op after the warm-up (7)
 *   min_ms   a batch repeats the call until it takes at least this (50)
 *   threads  hesvecth for h (solvers2 pfgh; 0 = serial)
 * env ASLPERF_IHD: ihd_limit before pfgh_read.
 * env ASLPERF_REPS: calls per batch for some ops instead of calibrating,
 *   e.g. "o=64,h=8" (letter=count, comma separated), so that two builds
 *   can time the same number of calls.
 * The driver rejects a reader the library does not implement and an op
 * the reader does not support (exit status 2).
 *
 * Output: key=value lines (PERF, MEM, OP, DONE), one per phase or op,
 * for a runner to parse; test/perf/README.md documents every key.  Per
 * op: calls per batch, min, median and max microseconds per call over
 * the batches, CPU/wall ratio, the sum of the error counts of the timed
 * calls and a checksum of one more call's result at the start point.
 * Memory: process peaks (they only grow) and live heap after read and at
 * the end, in MB; asl_m1_bytes is the library's own count of M1alloc
 * bytes (tot_M1z_bytes), exact.
 */
#include <stdlib.h>
#include <string.h>
#include "asl_pfgh.h"
#include "perfmeter.h"

#define MAXB 64

static char *stub;
static int rdcode, nbatch = 7, threads;
static long ncall;	/* calls since prepare_op: alternates the point */
static long nerr_sum;	/* sum of *nerror over the timed calls */
static double min_s = 0.05;
static real *x0, *x1, *y, *w, *p0, *p1;
static size_t wn;	/* length of w */
static fint ne, sph_nz;	/* sph_nz: sphsetup's count */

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

/* exit 2 if an op of ops needs what the reader lacks: h needs Hessians */
/* (fgh, pfgh), s pfgh (sphsetup needs pfgh_read in both libraries) */
 static void
check_ops(const char *ops)
{
	if ((strchr(ops, 'h') && rdcode == ASL_read_fg)
	 || (strchr(ops, 's') && rdcode != ASL_read_pfgh)) {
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
	}

/* one call of op number k: odd k at x1 (direction p1), even k at x0 */
/* (p0); returns the objective value for o, else 0 */
 static real
call_op(ASL *asl, int op, long k)
{
	real *x = (k & 1) ? x1 : x0, f = 0.;
	int no = n_obj ? 0 : -1;
	ne = 0;
	switch(op) {
	  case 'o': f = objval(0, x, &ne); break;
	  case 'g': objgrd(0, x, w, &ne); break;
	  case 'c': conval(x, w, &ne); break;
	  case 'j': jacval(x, w, &ne); break;
	  case 'h': hvcomp(w, (k & 1) ? p1 : p0, no, 0, y); break;
	  case 's': sphes(w, no, 0, y); break;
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
	  case 'g': case 'h': n = n_var; break;
	  case 'c': n = n_con; break;
	  case 'j': n = nzc; break;
	  default:  n = sph_nz;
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

/* state an op needs before its calls; not timed.  The calls then */
/* start at x1 (ncall odd) so that no call repeats the last point. */
 static void
prepare_op(ASL *asl, int op)
{
	int no = n_obj ? 0 : -1;
	fint nz;
	eval_at(asl, x0);
	if (op == 's' && (size_t)(sph_nz = nz = sphsetup(no, 0, 1, 1)) >= wn)
		w = (real*)Realloc(w, (wn = nz + 1)*sizeof(real));
	if (op == 'h' || op == 's')
		hvinit(no, 0, y);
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

/* calibrate reps (warm-up), then nbatch batches; print one OP line */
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
	qsort(t, nbatch, sizeof(double), cmpd);
	printf("OP op=%s reps=%ld batches=%d min_us=%.3f med_us=%.3f "
		"max_us=%.3f cpu_per_wall=%.2f nerror=%ld checksum=%.15g\n",
		name, reps, nbatch, 1e6*t[0], 1e6*t[nbatch/2], 1e6*t[nbatch-1],
		(c1 - c0)/(w1 - w0), nerr_sum, cs);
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
	qsort(t, nbatch, sizeof(double), cmpd);
	printf("OP op=hvinit reps=1 batches=%d min_us=%.3f med_us=%.3f "
		"max_us=%.3f\n", nbatch, 1e6*t[0], 1e6*t[nbatch/2],
		1e6*t[nbatch-1]);
	}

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

/* hesvecth for solvers2 pfgh; elsewhere threads is ignored and set to */
/* 0, so that PERF shows the threads in effect */
 static void
set_threads(ASL *asl)
{
#ifdef ASLPERF_ASL2
	if (rdcode == ASL_read_pfgh) {
		((ASL_pfgh*)asl)->P.hesvecth = threads;
		return;
		}
#endif
	if (threads)
		fprintf(stderr, "threads ignored: solvers2 pfgh only\n");
	threads = 0;
	}

 static void
run_ops(ASL *asl, const char *ops)
{
	static const char *nm = "o" "objval\0g" "objgrd\0c" "conval\0"
		"j" "jacval\0h" "hvcomp\0s" "sphes";
	const char *s, *q;
	for(s = ops; *s; ++s) {
		for(q = nm; *q && *q != *s; q += strlen(q) + 1);
		if (*s == 'r' || !*q)
			continue;
		if ((*s == 'o' || *s == 'g') && !n_obj)
			continue;
		if ((*s == 'c' || *s == 'j') && !n_con)
			continue;
		if (*s == 'h' && rdcode == ASL_read_pfgh)
			time_hvinit(asl);
		time_op(asl, *s, q + 1);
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
		"nzc=%ld threads=%d\n", perf_platform(),
#ifdef ASLPERF_ASL2
		"asl2",
#else
		"asl",
#endif
		argv[2], n_var, n_con, n_obj, (long)nzc, threads);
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

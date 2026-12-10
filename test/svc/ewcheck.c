/* ewcheck stub reader interleave|error|threads
 *
 * Several evaluation workspaces of one problem (solvers2: ewalloc and
 * the routines that take an EvalWorkspace).  A driver gives each thread
 * its own workspace; what one workspace computes must not depend on
 * what the others do.
 *   reader: fg | pfgh
 *   "interleave": one thread.  Three workspaces (one allocated before
 *       sphsetup, one after it, and the problem's own) are each at a
 *       point of their own; the routines are called in turn, one
 *       routine in each workspace before the next routine (objval,
 *       conval, objgrd, jacval, conival, congrd, and with pfgh sphes
 *       and hvcomp).  Every result must be the one a new copy of the
 *       problem gives when it evaluates that point alone.  The round is
 *       made twice, the second time with the points exchanged; then
 *       xknown in one workspace must not make the point "known" in
 *       another.
 *   "error": a fixture with evaluation errors at its start point.  One
 *       workspace is at that point, one at another: the first reports
 *       the errors (through nerror, and with a null nerror by a jump to
 *       its own err_jmpw1), the second gives the values of that other
 *       point with no error.  The problem's global err_jmp1 is not set:
 *       it belongs to the problem's own workspace.
 *   "threads" (only when compiled with -DEWCHECK_THREADS, for the
 *       multithreaded library): two threads, each with its own
 *       workspace and point, repeat all routines; every result must be
 *       the one of the serial evaluation.
 * Tolerance 1e-13 (1 + |value|): the same code computes both sides.
 * Exit status: 0 = agreement, 3 = a difference, 2 = usage error.
 */
#include <string.h>
#include "asl.h"
#ifdef EWCHECK_THREADS
#include <pthread.h>
#endif

static const char *stub, *reader;
static int nbad, have_hes;
static fint nzh;	/* nonzeros of the sparse Hessian (pfgh) */

 static ASL *
open_problem(void)
{
	ASL *asl = ASL_alloc(strcmp(reader, "fg") ? ASL_read_pfgh : ASL_read_fg);
	FILE *nl = jac0dim((char*)stub, (fint)strlen(stub));

	X0 = (real*)Malloc((n_var + 1)*sizeof(real));
	if (!strcmp(reader, "fg"))
		fg_read(nl, 0);
	else if (!strcmp(reader, "pfgh"))
		pfgh_read(nl, 0);
	else {
		fprintf(stderr, "reader %s not available\n", reader);
		exit(2);
		}
	return asl;
}

/* The Hessian structure for all objectives (weights) and constraints. */
 static void
setup_hessian(ASL *asl)
{
	if (have_hes)
		nzh = sphsetup(-1, 1, 1, 0);
}

enum { OBJVAL, CONVAL, OBJGRD, JACVAL, CONIVAL, CONGRD, SPHES, HVCOMP,
	NSTEPS };
static const char *step_name[] = { "objval", "conval", "objgrd", "jacval",
	"conival", "congrd", "sphes", "hvcomp" };

 static size_t
step_size(ASL *asl, int step)
{
	switch (step) {
	  case OBJVAL:	return n_obj;
	  case CONVAL: case CONIVAL:	return n_con;
	  case OBJGRD:	return (size_t)n_obj*n_var;
	  case JACVAL:	return nzc;
	  case CONGRD:	return (size_t)n_con*n_var;
	  case SPHES:	return have_hes ? nzh : 0;
	  case HVCOMP:	return have_hes ? n_var : 0;
	  }
	return 0;
}

/* Where the results of a step start in a record of all steps. */
 static size_t
step_start(ASL *asl, int step)
{
	size_t n = 0;

	while (--step >= 0)
		n += step_size(asl, step);
	return n;
}

/* Weights 1, 2, .. for the objectives and multipliers 0.5, 1, .. in v
 * (n_obj + n_con numbers); a direction of ones behind them (n_var). */
 static real *
weights(ASL *asl)
{
	int i;
	real *v = (real*)Malloc((n_obj + n_con + n_var + 1)*sizeof(real));

	for (i = 0; i < n_obj; i++)
		v[i] = i + 1;
	for (i = 0; i < n_con; i++)
		v[n_obj + i] = 0.5*(i + 1);
	for (i = 0; i < n_var; i++)
		v[n_obj + n_con + i] = 1.;
	return v;
}

/* A call with nerror sets *nerror to 0 when it succeeds: the steps that
 * make several calls collect the flags in *ne (null: no nerror). */
 static void
collect(fint *ne, fint *e)
{
	if (ne && *e)
		*ne = 1;
	*e = 0;
}

/* One step in workspace ew at x; the results at their place in r. */
 static void
do_step(ASL *asl, EvalWorkspace *ew, int step, real *x, real *r, fint *ne)
{
	fint e0 = 0, *e = ne ? &e0 : 0;
	int i;
	real *ow, *v, *y;

	r += step_start(asl, step);
	switch (step) {
	  case OBJVAL:
		for (i = 0; i < n_obj; i++, collect(ne, &e0))
			r[i] = objval_ew(ew, i, x, e);
		break;
	  case CONVAL:
		if (n_con)
			conval_ew(ew, x, r, e);
		break;
	  case OBJGRD:
		for (i = 0; i < n_obj; i++, collect(ne, &e0))
			objgrd_ew(ew, i, x, r + (size_t)i*n_var, e);
		break;
	  case JACVAL:
		if (n_con)
			jacval_ew(ew, x, r, e);
		break;
	  case CONIVAL:
		for (i = 0; i < n_con; i++, collect(ne, &e0))
			r[i] = conival_ew(ew, i, x, e);
		break;
	  case CONGRD:
		for (i = 0; i < n_con; i++, collect(ne, &e0))
			congrd_ew(ew, i, x, r + (size_t)i*n_var, e);
		break;
	  case SPHES: case HVCOMP:
		if (!have_hes)
			break;
		v = weights(asl);
		ow = n_obj ? v : 0;
		y = n_con ? v + n_obj : 0;
		if (step == SPHES)
			sphes_ew(ew, r, -1, ow, y);
		else
			hvcomp_ew(ew, r, v + n_obj + n_con, -1, ow, y);
		free(v);
		break;
	  }
	collect(ne, &e0);
}

 static size_t
record_size(ASL *asl)
{
	return step_start(asl, NSTEPS) + 1;
}

/* All steps at x alone, on a new copy of the problem. */
 static real *
serial_record(real *x)
{
	ASL *asl = open_problem();
	fint ne = 0;
	int step;
	real *r;

	setup_hessian(asl);
	r = (real*)Malloc(record_size(asl)*sizeof(real));
	for (step = 0; step < NSTEPS; step++)
		do_step(asl, asl->i.Ew0, step, x, r, &ne);
	if (ne) {
		nbad++;
		printf("MISMATCH evaluation error in the serial run\n");
		}
	ASL_free(&asl);
	return r;
}

 static void
compare_step(ASL *asl, const char *what, int step, const real *r,
	const real *ref)
{
	size_t k, k0 = step_start(asl, step), n = step_size(asl, step);

	for (k = k0; k < k0 + n; k++)
		if (!(fabs(r[k] - ref[k]) <= 1e-13*(1. + fabs(ref[k])))) {
			nbad++;
			printf("MISMATCH %s, %s[%d]: %.17g, serial %.17g\n",
				what, step_name[step], (int)(k - k0), r[k],
				ref[k]);
			}
}

/* Point number k: the start point moved by k steps inside the bounds. */
 static real *
point(ASL *asl, int k)
{
	int i;
	real d, *x = (real*)Malloc((n_var + 1)*sizeof(real));

	for (i = 0; i < n_var; i++) {
		d = 0.01*k*(1. + fabs(X0[i]));
		x[i] = X0[i] + d <= LUv[2*i+1] ? X0[i] + d : X0[i] - d;
		}
	return x;
}

enum { NW = 3 };	/* workspaces, and points */

/* One round: each routine in every workspace before the next routine;
 * workspace w is at point (w + shift) mod NW. */
 static void
interleaved_round(ASL *asl, EvalWorkspace **ew, real **x, real **ref,
	real **r, int shift)
{
	static const char *name[NW] = { "workspace allocated before sphsetup",
		"workspace allocated after sphsetup", "the problem's workspace" };
	fint ne = 0;
	int p, step, w;

	for (step = 0; step < NSTEPS; step++)
		for (w = 0; w < NW; w++) {
			p = (w + shift)%NW;
			do_step(asl, ew[w], step, x[p], r[w], &ne);
			compare_step(asl, name[w], step, r[w], ref[p]);
			}
	if (ne) {
		nbad++;
		printf("MISMATCH evaluation error in a workspace\n");
		}
}

/* xknown in workspace 0 at point 0: workspace 1 must still notice a new
 * point, and workspace 0 must keep its own. */
 static void
known_in_one(ASL *asl, EvalWorkspace **ew, real **x, real **ref, real **r)
{
	fint ne = 0;

	xknowne_ew(ew[0], x[0], &ne);
	do_step(asl, ew[1], OBJVAL, x[2], r[1], &ne);
	do_step(asl, ew[1], CONVAL, x[2], r[1], &ne);
	do_step(asl, ew[0], OBJVAL, x[0], r[0], &ne);
	do_step(asl, ew[0], CONVAL, x[0], r[0], &ne);
	xunknown_ew(ew[0]);
	compare_step(asl, "other workspace after xknown", OBJVAL, r[1], ref[2]);
	compare_step(asl, "other workspace after xknown", CONVAL, r[1], ref[2]);
	compare_step(asl, "workspace with xknown", OBJVAL, r[0], ref[0]);
	compare_step(asl, "workspace with xknown", CONVAL, r[0], ref[0]);
	if (ne) {
		nbad++;
		printf("MISMATCH evaluation error with xknown\n");
		}
}

 static void
mode_interleave(void)
{
	ASL *asl = open_problem();
	EvalWorkspace *ew[NW];
	int w;
	real *r[NW], *ref[NW], *x[NW];

	ew[0] = ewalloc();
	setup_hessian(asl);
	ew[1] = ewalloc();
	ew[2] = asl->i.Ew0;
	for (w = 0; w < NW; w++) {
		x[w] = point(asl, w);
		ref[w] = serial_record(x[w]);
		r[w] = (real*)Malloc(record_size(asl)*sizeof(real));
		}
	interleaved_round(asl, ew, x, ref, r, 0);
	interleaved_round(asl, ew, x, ref, r, 1);
	known_in_one(asl, ew, x, ref, r);
}

/* Which steps have an error at x: each as the first call at x of a new
 * copy of the problem. */
 static void
serial_errors(real *x, int *err)
{
	ASL *asl;
	fint ne;
	int step;
	real *r;

	for (step = 0; step < CONGRD + 1; step++) {
		asl = open_problem();
		r = (real*)Malloc(record_size(asl)*sizeof(real));
		ne = 0;
		do_step(asl, asl->i.Ew0, step, x, r, &ne);
		err[step] = ne != 0;
		free(r);
		ASL_free(&asl);
		}
}

static Jmp_buf jb;

/* A step with a null nerror in ew, which has its own err_jmpw1: 1 if
 * the library jumped there.  xunknown afterwards: the interrupted
 * routine may have left the point marked as known. */
 static int
jumping_step(ASL *asl, EvalWorkspace *ew, int step, real *x, real *r)
{
	volatile int jumped = 0;

	ew->err_jmpw1 = &jb;
	if (setjmp(jb.jb))
		jumped = 1;
	else
		do_step(asl, ew, step, x, r, 0);
	ew->err_jmpw1 = 0;
	xunknown_ew(ew);
	return jumped;
}

 static void
mode_error(void)
{
	ASL *asl = open_problem();
	EvalWorkspace *bad = ewalloc(), *good = ewalloc();
	fint ne;
	int err[NSTEPS], nerr = 0, pass, step;
	real *r, *ref, *x1 = point(asl, 1);

	ref = serial_record(x1);
	serial_errors(X0, err);
	r = (real*)Malloc(record_size(asl)*sizeof(real));
	for (pass = 0; pass < 2; pass++)
		for (step = 0; step < CONGRD + 1; step++) {
			nerr += err[step];
			/* an error may be reported only by the first call
			 * at a point: come from another one */
			ne = 0;
			do_step(asl, bad, OBJVAL, x1, r, &ne);
			if (pass) {
				if (jumping_step(asl, bad, step, X0, r) != err[step]) {
					nbad++;
					printf("MISMATCH %s: jump expected: %d\n",
						step_name[step], err[step]);
					}
				}
			else {
				ne = 0;
				do_step(asl, bad, step, X0, r, &ne);
				if ((ne != 0) != err[step]) {
					nbad++;
					printf("MISMATCH %s: error flag %d, "
						"serial %d\n", step_name[step],
						(int)ne, err[step]);
					}
				}
			ne = 0;
			do_step(asl, good, step, x1, r, &ne);
			compare_step(asl, "workspace at the other point", step,
				r, ref);
			if (ne) {
				nbad++;
				printf("MISMATCH %s: error in the workspace at "
					"the other point\n", step_name[step]);
				}
			}
	if (!nerr) {
		nbad++;
		printf("MISMATCH no evaluation error at the start point\n");
		}
}

#ifdef EWCHECK_THREADS
enum { NT = 2, REPEAT = 200 };

typedef struct Job {
	ASL *asl;
	EvalWorkspace *ew;
	real *x, *ref, *r;
	int nbad, id;
} Job;

/* All steps REPEAT times in the thread's workspace; counts the results
 * that differ from the serial ones (printing is left to the caller). */
 static void *
thread_main(void *v)
{
	Job *j = (Job*)v;
	ASL *asl = j->asl;
	fint ne = 0;
	int rep, step;
	size_t k, n = record_size(asl) - 1;

	for (rep = 0; rep < REPEAT; rep++) {
		for (step = 0; step < NSTEPS; step++)
			do_step(asl, j->ew, step, j->x, j->r, &ne);
		for (k = 0; k < n; k++)
			if (!(fabs(j->r[k] - j->ref[k])
					<= 1e-13*(1. + fabs(j->ref[k]))))
				j->nbad++;
		if (ne)
			j->nbad++;
		}
	return 0;
}

 static void
mode_threads(void)
{
	ASL *asl = open_problem();
	Job job[NT];
	pthread_t th[NT];
	int t;

	setup_hessian(asl);
	for (t = 0; t < NT; t++) {
		job[t].asl = asl;
		job[t].ew = ewalloc();
		job[t].x = point(asl, t);
		job[t].ref = serial_record(job[t].x);
		job[t].r = (real*)Malloc(record_size(asl)*sizeof(real));
		job[t].nbad = 0;
		job[t].id = t;
		}
	for (t = 0; t < NT; t++) {
		int rc = pthread_create(&th[t], 0, thread_main, &job[t]);
		if (rc) {
			fprintf(stderr, "pthread_create: %s\n", strerror(rc));
			exit(2);
			}
		}
	for (t = 0; t < NT; t++) {
		int rc = pthread_join(th[t], 0);
		if (rc) {
			fprintf(stderr, "pthread_join: %s\n", strerror(rc));
			exit(2);
			}
		if (job[t].nbad) {
			nbad += job[t].nbad;
			printf("MISMATCH thread %d: %d results differ from "
				"the serial ones\n", t, job[t].nbad);
			}
		}
}
#endif

 int
main(int argc, char **argv)
{
	if (argc < 4) {
		fprintf(stderr, "usage: ewcheck stub reader "
			"interleave|error|threads\n");
		return 2;
		}
	stub = argv[1];
	reader = argv[2];
	have_hes = !strcmp(reader, "pfgh");
	if (!strcmp(argv[3], "interleave"))
		mode_interleave();
	else if (!strcmp(argv[3], "error"))
		mode_error();
#ifdef EWCHECK_THREADS
	else if (!strcmp(argv[3], "threads"))
		mode_threads();
#endif
	else
		return 2;
	printf("ewcheck %s: %d mismatches\n", argv[3], nbad);
	return nbad ? 3 : 0;
}

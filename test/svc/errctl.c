/* errctl stub reader case [routine index]
 *
 * How an evaluation error reaches the caller.  The fixture has errors
 * at its start point.  A routine called with a nonnegative *nerror
 * returns the error there; with a null nerror, or *nerror < 0, the
 * library prints a message that names the objective or constraint and
 * then jumps to err_jmp1, or without it ends the program with status 1;
 * with err_jmp set it jumps there first, without a message.
 *   reader: fg | fgh | pfgh
 *   case "jmp1": err_jmp1 set, nerror null
 *        "jmp": err_jmp set, nerror null
 *        "both": err_jmp and err_jmp1 set, nerror null: err_jmp is taken
 *        "neg": err_jmp1 set, *nerror = -1
 *        "xkjmp1", "xkjmp": as jmp1 and jmp, with xknown(x) before
 *            the call (it may be xknown that meets the error) and
 *            xunknown() after it
 *        "state": as jmp1, and the caller does nothing after a jump
 *        "exit": no jump buffer, nerror null: the named routine ends the
 *            program (the test checks the status and the message)
 *        "exitneg": the same with *nerror = -1
 * For every routine (objval and objgrd of each objective, conval,
 * jacval, conival and congrd of each constraint) the jump cases print
 * whether it has an error at the start point, taken from a call with
 * nerror on a second copy of the problem, and check that the jump was
 * taken exactly then, and to the right buffer.  Afterwards all routines
 * are called at another point, where the values must be those of the
 * second copy, and the start point must give its errors again.
 * After a jump the cases other than "state" call xunknown(), so that
 * they do not depend on what the interrupted routine left behind;
 * "state" checks that nothing is left: the next call must notice a new
 * point without that.
 * The messages go to the standard error output; the standard output
 * is the same for every reader and is compared with an expected file.
 * Exit status: 0 = as expected, 3 = a difference, 2 = usage error,
 * 1 = from the library (cases exit and exitneg).
 * Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include <string.h>
#include "asl.h"

static const char *stub, *reader;
static int nbad;

 static ASL *
open_problem(real **x0)
{
	ASL *asl = ASL_alloc(strcmp(reader, "fg") ? strcmp(reader, "fgh")
		? ASL_read_pfgh : ASL_read_fgh : ASL_read_fg);
	FILE *nl = jac0dim((char*)stub, (fint)strlen(stub));

	X0 = (real*)Malloc((n_var + 1)*sizeof(real));
	if (!strcmp(reader, "fg"))
		fg_read(nl, 0);
#ifndef DERIVCHECK_ASL2	/* solvers2 declares fgh_read without defining it */
	else if (!strcmp(reader, "fgh"))
		fgh_read(nl, 0);
#endif
	else if (!strcmp(reader, "pfgh"))
		pfgh_read(nl, 0);
	else {
		fprintf(stderr, "reader %s not available\n", reader);
		exit(2);
		}
	*x0 = X0;
	return asl;
}

static const char *routine_name[] = { "objval", "objgrd", "conval",
	"jacval", "conival", "congrd" };
enum { OBJVAL, OBJGRD, CONVAL, JACVAL, CONIVAL, CONGRD, NROUTINES };

/* Routine "kind" for objective or constraint i at x; the results in r
 * (room for max(n_var, n_con, nzc) + 1 numbers). */
 static void
call(ASL *asl, int kind, int i, real *x, real *r, fint *ne)
{
	switch (kind) {
	  case OBJVAL:	r[0] = objval(i, x, ne); break;
	  case OBJGRD:	objgrd(i, x, r, ne); break;
	  case CONVAL:	conval(x, r, ne); break;
	  case JACVAL:	jacval(x, r, ne); break;
	  case CONIVAL:	r[0] = conival(i, x, ne); break;
	  case CONGRD:	congrd(i, x, r, ne); break;
	  }
}

 static int
result_size(ASL *asl, int kind)
{
	switch (kind) {
	  case OBJGRD: case CONGRD:	return n_var;
	  case CONVAL:	return n_con;
	  case JACVAL:	return nzc;
	  }
	return 1;
}

/* How often routine "kind" is called: once, or for each objective or
 * constraint. */
 static int
index_count(ASL *asl, int kind)
{
	if (kind == OBJVAL || kind == OBJGRD)
		return n_obj;
	if (kind == CONVAL || kind == JACVAL)
		return n_con > 0;
	return n_con;
}

/* Makes the next call at the start point a call at a new point: an
 * error may be reported only by the first call at a point. */
 static void
visit(ASL *asl, real *other)
{
	fint ne = 0;

	if (n_obj)
		objval(0, other, &ne);
	else
		conival(0, other, &ne);
}

 static void
second_point(ASL *asl, const real *x, real *x1)
{
	int i;
	real d;

	for (i = 0; i < n_var; i++) {
		d = 1e-3*(1. + fabs(x[i]));
		x1[i] = x[i] + d <= LUv[2*i+1] ? x[i] + d : x[i] - d;
		}
}

 static void
mismatch(const char *what, int kind, int i)
{
	nbad++;
	printf("MISMATCH %s %d: %s\n", routine_name[kind], i, what);
}

typedef struct Setup {
	int use_jmp, use_jmp1;	/* which buffers the caller sets */
	int negative;		/* *nerror = -1 instead of a null nerror */
	int known;		/* xknown before the call, xunknown after */
	int expected;		/* buffer an error must jump to: 1 or 2 */
	int recover;		/* xunknown after a jump */
} Setup;

static Jmp_buf jb, jb1;

/* One call at x under the setup; returns 0 if it came back, 1 for a
 * jump to err_jmp, 2 for a jump to err_jmp1. */
 static int
jumping_call(ASL *asl, const Setup *s, int kind, int i, real *x, real *r)
{
	static fint ne;
	volatile int jumped = 0;

	ne = -1;
	err_jmp = s->use_jmp ? &jb : 0;
	err_jmp1 = s->use_jmp1 ? &jb1 : 0;
	if (setjmp(jb.jb))
		jumped = 1;
	else if (setjmp(jb1.jb))
		jumped = 2;
	else {
		if (s->known)
			xknown(x);
		call(asl, kind, i, x, r, s->negative ? &ne : 0);
		}
	/* The function that established these jump targets is returning. */
	err_jmp = err_jmp1 = 0;
	if (s->known || (jumped && s->recover))
		xunknown();
	return jumped;
}

/* Every routine at the start point x: the reference copy says whether
 * it has an error there. */
 static void
error_point(ASL *asl, ASL *ref, const Setup *s, real *x, real *xr, real *x1,
	real *r)
{
	fint ne;
	int i, jumped, kind;

	for (kind = 0; kind < NROUTINES; kind++)
		for (i = 0; i < index_count(asl, kind); i++) {
			visit(ref, x1);
			ne = 0;
			call(ref, kind, i, xr, r, &ne);
			printf("%s %d: %s\n", routine_name[kind], i,
				ne ? "error" : "no error");
			visit(asl, x1);
			jumped = jumping_call(asl, s, kind, i, x, r);
			if (jumped != (ne ? s->expected : 0)) {
				printf("jumped: %d\n", jumped);
				mismatch("wrong jump", kind, i);
				}
			}
}

/* After the jumps: the values at another point, with nerror. */
 static void
good_point(ASL *asl, ASL *ref, real *x1, real *r, real *rr)
{
	fint ne, ner;
	int i, k, kind;

	err_jmp = err_jmp1 = 0;
	for (kind = 0; kind < NROUTINES; kind++)
		for (i = 0; i < index_count(asl, kind); i++) {
			ne = ner = 0;
			call(asl, kind, i, x1, r, &ne);
			call(ref, kind, i, x1, rr, &ner);
			if (ne || ner)
				mismatch("error at the other point", kind, i);
			for (k = 0; k < result_size(asl, kind); k++)
				if (r[k] != rr[k])
					mismatch("value at the other point",
						kind, i);
			}
}

/* The start point again, with nerror: the errors are still reported. */
 static void
error_point_again(ASL *asl, ASL *ref, real *x, real *xr, real *x1, real *r)
{
	fint ne, ner;
	int i, kind;

	for (kind = 0; kind < NROUTINES; kind++)
		for (i = 0; i < index_count(asl, kind); i++) {
			visit(ref, x1);
			visit(asl, x1);
			ne = ner = 0;
			call(ref, kind, i, xr, r, &ner);
			call(asl, kind, i, x, r, &ne);
			if (!ne != !ner)
				mismatch("error flag at the start point again",
					kind, i);
			}
}

 static void
jump_case(const Setup *s)
{
	real *r, *rr, *x, *x1, *xr;
	ASL *asl = open_problem(&x), *ref = open_problem(&xr);
	size_t n = n_var + n_con + nzc + 1;

	r = (real*)Malloc((2*n + n_var)*sizeof(real));
	rr = r + n;
	x1 = rr + n;
	second_point(asl, x, x1);
	error_point(asl, ref, s, x, xr, x1, r);
	good_point(asl, ref, x1, r, rr);
	error_point_again(asl, ref, x, xr, x1, r);
}

/* No jump buffer: the library ends the program in the call. */
 static void
exit_case(const char *routine, int i, int negative)
{
	fint ne = -1;
	int kind;
	real *r, *x;
	ASL *asl = open_problem(&x);

	r = (real*)Malloc((n_var + n_con + nzc + 1)*sizeof(real));
	for (kind = 0; kind < NROUTINES; kind++)
		if (!strcmp(routine, routine_name[kind]))
			call(asl, kind, i, x, r, negative ? &ne : 0);
	printf("%s %d returned\n", routine, i);
}

static const struct { const char *name; Setup s; } cases[] = {
	{ "jmp1",   { 0, 1, 0, 0, 2, 1 } },
	{ "jmp",    { 1, 0, 0, 0, 1, 1 } },
	{ "both",   { 1, 1, 0, 0, 1, 1 } },
	{ "neg",    { 0, 1, 1, 0, 2, 1 } },
	{ "xkjmp1", { 0, 1, 0, 1, 2, 1 } },
	{ "xkjmp",  { 1, 0, 0, 1, 1, 1 } },
	{ "state",  { 0, 1, 0, 0, 2, 0 } },
};

 int
main(int argc, char **argv)
{
	size_t k;

	if (argc < 4) {
		fprintf(stderr, "usage: errctl stub reader "
			"jmp1|jmp|both|neg|xkjmp1|xkjmp|state|exit|exitneg "
			"[routine index]\n");
		return 2;
		}
	setvbuf(stdout, 0, _IONBF, 0);	/* keeps the order of the outputs */
	/* The library's messages go to stderr; the test compares stdout.
	 * On MS Windows the library's default Stderr writes to the standard
	 * output handle (stderr.c), so choose it here. */
	Stderr = stderr;
	stub = argv[1];
	reader = argv[2];
	if (!strncmp(argv[3], "exit", 4) && argc > 5) {
		exit_case(argv[4], atoi(argv[5]), argv[3][4] != 0);
		return 3;	/* the call came back */
		}
	for (k = 0; k < sizeof(cases)/sizeof(cases[0]); k++)
		if (!strcmp(argv[3], cases[k].name)) {
			jump_case(&cases[k].s);
			printf("errctl: %d mismatches\n", nbad);
			return nbad ? 3 : 0;
			}
	return 2;
}

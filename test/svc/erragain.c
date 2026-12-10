/* erragain stub reader entry [ws2] [xk|xk0] [objrep]
 *
 * An evaluation error at a point, then more calls at the same point.
 * The fixture has an evaluation error at its start point x that the
 * entry point meets.  The entry point must report it on every call at
 * x: the first one, a second one right after it, one after another
 * routine met the error, and one after a visit to a point x1 without
 * errors.  At x1 its results must equal those of a new copy of the
 * problem that evaluates x1 alone (the failed evaluations must leave
 * nothing behind), before and after the return to x.
 *   reader: fg | fgh | pfgh | qp (qp_read; in solvers2 it is fg_read)
 *   entry: objval (objective 0), conval, objgrd (objective 0), jacval,
 *       xknowne (then objval and conval at the known point, and
 *       xunknown), and for fgh and pfgh hvcomp, hvcompd (objective 0),
 *       for pfgh also sphes (after sphsetup) and fullhes.  The Hessian
 *       routines use weight 1 for every objective and constraint and
 *       the direction (1, .., 1); they have no x argument and work at
 *       the point of the last evaluation, so a call "at p" is objval of
 *       every objective and conval at p (nerror), then the routine; an
 *       error in it jumps to err_jmp (solvers2: the workspace's
 *       err_jmpw), and xunknown() follows the jump, as in errctl.c.
 *       In pfgh the first call at x evaluates itself, at the start
 *       point, without objval and conval before it.  fgh's Hessian
 *       routines do not evaluate: they use the last evaluation, and an
 *       error in a function body is reported by that evaluation.  So in
 *       fgh every call is objval and conval, then the routine, and an
 *       error of either counts as reported; the routine itself must
 *       only not crash.
 *   ws2 (solvers2): the calls at x go to a workspace of their own, and
 *       between any two of them a second workspace evaluates x1, which
 *       must give the results of the new copy.
 * The steps at x, each of which must report the error:
 *   1. the first call at x;
 *   2. the call again;
 *   3. another routine that meets the error (conval; objgrd for the
 *      entry conval), then the call;
 *   4. after the call at x1: the call at x, and once more.
 * At x1, right after its first call there, the call again must give
 * the same results without a new evaluation (nxval unchanged): the
 * successful evaluation of x1 must have ended the re-evaluation after
 * the error at x.
 * Entries with nerror (pfgh only): sphese (after sphsetup), fullhese,
 *       duthese, hvinite, hvcompe, hvcompde and hvcompse (hvcomps with
 *       all variables), with the weights and direction above.  They
 *       catch the error themselves and report it in *nerror.  The steps:
 *   1. the routine at x (the start point, which it evaluates itself;
 *      hvcompde and hvcompse: objval of every objective first, then
 *      the routine for each constraint and objective 0 up to the first
 *      error) must report the error;
 *   2. then objval of objective 0 and conval at x1, without xknown,
 *      must give the results of the new copy at x1: the routine must
 *      not leave x marked as known (it marks x known while it works).
 *   xk: xknowne(x) first, which must succeed (an error in a function
 *      body, not in a shared defined variable); after step 1, x must
 *      still be known: objval of objective 0 and conval through the
 *      array x1 must give the errors and values of a new copy at x.
 *      Then xunknown, and step 2.
 *   objrep: the problem is read with ASL_obj_replace_ineq and
 *      ASL_obj_replace_eq (also its new copies), so that the routines
 *      are those of objective replacement.
 * Entries after values with want_deriv = 0: wdobjgrd (objective 0),
 *       wdcongrd (constraint 0) and wdjacval.  The fixture has an error
 *       at x only in a derivative.  objval of every objective and
 *       conval at x with want_deriv = 0 must report none; then objgrd,
 *       congrd or jacval at x with want_deriv restored must report the
 *       error, which the values left uncomputed; then the call at x1
 *       must give the results of the new copy.  xk: the calls at x
 *       come between xknowne(x) and xunknown.  xk0: the same, with
 *       want_deriv = 0 already at xknowne(x), so that no shared defined
 *       variable has its derivatives at x when the values (ending on a
 *       linear row) come; the derivative call must still report the
 *       error, as that of its own function.
 * Tolerance 1e-13 (1 + |value|): the same code computes both sides; a
 * NaN on either side is a difference.
 * Exit status: 0 = as expected, 3 = a difference, 2 = usage error.
 * Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include <string.h>
#include "asl.h"

#ifdef DERIVCHECK_ASL2
typedef EvalWorkspace Ews;
#define OBJVAL(i,x,ne)	objval_ew(ew,i,x,ne)
#define OBJGRD(i,x,g,ne)	objgrd_ew(ew,i,x,g,ne)
#define CONVAL(x,c,ne)	conval_ew(ew,x,c,ne)
#define JACVAL(x,j,ne)	jacval_ew(ew,x,j,ne)
#define CONGRD(i,x,g,ne)	congrd_ew(ew,i,x,g,ne)
#define XKNOWNE(x,ne)	xknowne_ew(ew,x,ne)
#define XUNKNOWN()	xunknown_ew(ew)
#define HVCOMP(h,p,ow,y)	hvcomp_ew(ew,h,p,-1,ow,y)
#define HVCOMPD(h,p)	hvcompd_ew(ew,h,p,-1)
#define SPHES(h,ow,y)	sphes_ew(ew,h,-1,ow,y)
#define FULLHES(h,ow,y)	fullhes_ew(ew,h,n_var,-1,ow,y)
#define ERR_JMP		ew->err_jmpw
#define OWN_EW(asl)	(asl)->i.Ew0
#define HES_ARG		ew	/* first argument of asl->p.Sphese etc. */
#define NXVAL(asl,ew)	(size_t)(ew)->nxval
#define WANTDERIV	ew->wantderiv	/* per workspace */
#else
typedef void Ews;	/* solvers: one evaluation state per problem */
#define OBJVAL(i,x,ne)	objval(i,x,ne)
#define OBJGRD(i,x,g,ne)	objgrd(i,x,g,ne)
#define CONVAL(x,c,ne)	conval(x,c,ne)
#define JACVAL(x,j,ne)	jacval(x,j,ne)
#define CONGRD(i,x,g,ne)	congrd(i,x,g,ne)
#define XKNOWNE(x,ne)	xknowne(x,ne)
#define XUNKNOWN()	xunknown()
#define HVCOMP(h,p,ow,y)	hvcomp(h,p,-1,ow,y)
#define HVCOMPD(h,p)	hvcompd(h,p,-1)
#define SPHES(h,ow,y)	sphes(h,-1,ow,y)
#define FULLHES(h,ow,y)	fullhes(h,n_var,-1,ow,y)
#define ERR_JMP		err_jmp
#define OWN_EW(asl)	(Ews*)0
#define HES_ARG		asl
#define NXVAL(asl,ew)	(size_t)(asl)->i.nxval
#define WANTDERIV	want_deriv
#endif

static const char *stub, *reader;
static int nbad;
static fint nzh;	/* nonzeros of the sparse Hessian (entry sphes) */

enum { OBJVAL, CONVAL, OBJGRD, JACVAL, XKNOWNE, HVCOMP, HVCOMPD, SPHES,
	FULLHES, SPHESE, FULLHESE, DUTHESE, HVINITE, HVCOMPE, HVCOMPDE,
	HVCOMPSE, WDOBJGRD, WDCONGRD, WDJACVAL, NENTRIES };
static const char *entry_name[] = { "objval", "conval", "objgrd",
	"jacval", "xknowne", "hvcomp", "hvcompd", "sphes", "fullhes",
	"sphese", "fullhese", "duthese", "hvinite", "hvcompe", "hvcompde",
	"hvcompse", "wdobjgrd", "wdcongrd", "wdjacval" };
static int entry;
static int known;	/* option "xk": xknowne at x before the call;
			 * "xk0" (2): with want_deriv = 0 */
static int rflags;	/* option "objrep": the reader's flags */
static int ws2;		/* option "ws2" (solvers2) */

 static ASL *
open_problem(void)
{
	ASL *asl = ASL_alloc(!strcmp(reader, "pfgh") ? ASL_read_pfgh
		: !strcmp(reader, "fgh") ? ASL_read_fgh : ASL_read_fg);
	FILE *nl = jac0dim((char*)stub, (fint)strlen(stub));

	X0 = (real*)Malloc((n_var + 1)*sizeof(real));
	if (!strcmp(reader, "fg"))
		fg_read(nl, rflags);
	else if (!strcmp(reader, "qp")) {
		qp_read(nl, rflags);
		qp_opify();	/* evaluation after qp_read needs it */
		}
#ifndef DERIVCHECK_ASL2	/* solvers2 declares fgh_read without defining it */
	else if (!strcmp(reader, "fgh"))
		fgh_read(nl, rflags);
#endif
	else if (!strcmp(reader, "pfgh"))
		pfgh_read(nl, rflags);
	else {
		fprintf(stderr, "reader %s not available\n", reader);
		exit(2);
		}
	if (entry == SPHES || entry == SPHESE)	/* the structure once, */
		nzh = sphsetup(-1, 1, 1, 1);	/* as a driver does */
	return asl;
}

 static int
hessian_entry(void)
{
	return entry >= HVCOMP && entry < WDOBJGRD;
}

 static int
nerror_entry(void)
{
	return entry >= SPHESE && entry < WDOBJGRD;
}

/* Number of results of the entry point. */
 static size_t
result_size(ASL *asl)
{
	switch (entry) {
	  case OBJVAL:	return 1;
	  case CONVAL:	return n_con;
	  case JACVAL:
	  case WDJACVAL: return nzc;
	  case XKNOWNE:	return 1 + n_con;
	  case SPHES:	return nzh;
	  case FULLHES:	return (size_t)n_var*n_var;
	  }
	return n_var;	/* objgrd, congrd, hvcomp, hvcompd */
}

/* Weights 1 for the objectives and constraints, then the direction
 * (1, .., 1): n_obj + n_con + n_var numbers. */
 static real *
ones(ASL *asl)
{
	int i, n = n_obj + n_con + n_var;
	real *v = (real*)Malloc((n + 1)*sizeof(real));

	for (i = 0; i < n; i++)
		v[i] = 1.;
	return v;
}

/* objval of every objective and conval at p, for the Hessian routines;
 * 1 if one of them reported an error. */
 static int
evaluate_at(ASL *asl, Ews *ew, real *p, real *c)
{
	fint ne;
	int i, err = 0;

	for (i = 0; i < n_obj; i++) {
		ne = 0;
		OBJVAL(i, p, &ne);
		err |= ne != 0;
		}
	ne = 0;
	if (n_con)
		CONVAL(p, c, &ne);
	return err | (ne != 0);
}

static Jmp_buf jb;

/* The Hessian routine of the entry at the point of the last evaluation;
 * 1 if it reported an error (by a jump). */
 static int
hessian_call(ASL *asl, Ews *ew, real *r)
{
	real *v = ones(asl), *ow = n_obj ? v : 0, *y = n_con ? v + n_obj : 0;
	real *d = v + n_obj + n_con;
	volatile int jumped = 0;

	ERR_JMP = &jb;
	if (setjmp(jb.jb))
		jumped = 1;
	else switch (entry) {
	  case HVCOMP:	HVCOMP(r, d, ow, y); break;
	  case HVCOMPD:	HVCOMPD(r, d); break;
	  case SPHES:	SPHES(r, ow, y); break;
	  case FULLHES:	FULLHES(r, ow, y); break;
	  }
	ERR_JMP = 0;
	if (jumped)	/* as in errctl.c: the interrupted routine may */
		XUNKNOWN();	/* have left the point marked as known */
	free(v);
	return jumped;
}

/* xknowne at p, then objval of objective 0 and conval at the known
 * point; xunknown afterwards in any case. */
 static int
known_call(ASL *asl, Ews *ew, real *p, real *r)
{
	fint ne = 0;

	XKNOWNE(p, &ne);
	if (!ne && n_obj)
		r[0] = OBJVAL(0, p, &ne);
	if (!ne && n_con)
		CONVAL(p, r + 1, &ne);
	XUNKNOWN();
	return ne != 0;
}

/* The entry point at p; with "fresh", the Hessian routines evaluate at p
 * first (see the comment at the top).  Returns 1 for an error. */
 static int
call_at(ASL *asl, Ews *ew, real *p, real *r, int fresh)
{
	fint ne = 0;

	if (hessian_entry()) {
		/* fgh: the evaluation reports errors (comment at the top);
		 * pfgh: the routine must report them itself */
		int fgh = !strcmp(reader, "fgh"), err = 0;

		if (fresh || fgh)
			err = evaluate_at(asl, ew, p, r) && fgh;
		return hessian_call(asl, ew, r) | err;
		}
	switch (entry) {
	  case OBJVAL:	r[0] = OBJVAL(0, p, &ne); break;
	  case CONVAL:	CONVAL(p, r, &ne); break;
	  case OBJGRD:
	  case WDOBJGRD: OBJGRD(0, p, r, &ne); break;
	  case WDCONGRD: CONGRD(0, p, r, &ne); break;
	  case JACVAL:
	  case WDJACVAL: JACVAL(p, r, &ne); break;
	  case XKNOWNE:	return known_call(asl, ew, p, r);
	  }
	return ne != 0;
}

/* The nerror entry at the point of the last evaluation (none yet: the
 * start point); returns *nerror. */
 static fint
nerror_call(ASL *asl, Ews *ew, real *r)
{
	real *v = ones(asl), *ow = n_obj ? v : 0, *y = n_con ? v + n_obj : 0;
	real *d = v + n_obj + n_con;
	varno_t i, *z = (varno_t*)Malloc((n_var + 1)*sizeof(varno_t));
	fint ne = 0;

	for (i = 0; i < n_var; i++)
		z[i] = i;
	switch (entry) {
	  case SPHESE:	asl->p.Sphese(HES_ARG, 0, r, -1, ow, y, &ne); break;
	  case FULLHESE: asl->p.Fulhese(HES_ARG, r, n_var, -1, ow, y, &ne);
			break;
	  case DUTHESE:	asl->p.Duthese(HES_ARG, r, -1, ow, y, &ne); break;
	  case HVINITE:	asl->p.Hvinite(HES_ARG, ihd_limit, -1, ow, y, &ne);
			break;
	  case HVCOMPE:	asl->p.Hvcompe(HES_ARG, r, d, -1, ow, y, &ne); break;
	  default:	/* hvcompde, hvcompse: each constraint, then */
			/* objective 0, up to the first error */
		for (i = 0; i <= n_con && !ne; i++) {
			int co = i < n_con ? (int)i : -1;
			if (entry == HVCOMPDE)
				asl->p.Hvcompde(HES_ARG, r, d, co, &ne);
			else
				asl->p.Hvcompse(HES_ARG, r, d, co, n_var, z,
					&ne);
			}
	  }
	free(z);
	free(v);
	return ne;
}

/* objval of objective 0 and conval at p: 1 + n_con results in r, the
 * error flags of the two calls in err[0] and err[1]. */
 static void
values_flags(ASL *asl, Ews *ew, real *p, real *r, int *err)
{
	fint ne = 0;

	r[0] = 0.;
	if (n_obj)
		r[0] = OBJVAL(0, p, &ne);
	err[0] = ne != 0;
	ne = 0;
	if (n_con)
		CONVAL(p, r + 1, &ne);
	err[1] = ne != 0;
}

/* objval of objective 0 and conval at p, without xknown: 1 + n_con
 * results; returns 1 for an error. */
 static int
values_at(ASL *asl, Ews *ew, real *p, real *r)
{
	int err[2];

	values_flags(asl, ew, p, r, err);
	return err[0] | err[1];
}

/* Another routine that meets the error at x; returns its error flag. */
 static int
other_routine(ASL *asl, Ews *ew, real *x, real *r)
{
	fint ne = 0;

	if (entry == CONVAL)
		OBJGRD(0, x, r, &ne);
	else
		CONVAL(x, r, &ne);
	return ne != 0;
}

 static void
mismatch(const char *what)
{
	nbad++;
	printf("MISMATCH %s %s\n", entry_name[entry], what);
}

/* The call at x1 against the new copy's results ref; fresh as in
 * call_at. */
 static void
check_at_x1(ASL *asl, Ews *ew, real *x1, real *r, real *ref, int fresh,
	const char *what)
{
	size_t k, n = result_size(asl);

	if (call_at(asl, ew, x1, r, fresh))
		mismatch(what);	/* an error at the point without errors */
	for (k = 0; k < n; k++)
		if (!(fabs(r[k] - ref[k]) <= 1e-13*(1. + fabs(ref[k])))) {
			nbad++;
			printf("MISMATCH %s %s [%d]: %.17g, new copy %.17g\n",
				entry_name[entry], what, (int)k, r[k], ref[k]);
			}
}

 static void
check_other_point(ASL *asl, Ews *ew, real *x1, real *r, real *ref,
	const char *what)
{
	check_at_x1(asl, ew, x1, r, ref, 1, what);
}

/* The results at x1 of a new copy of the problem. */
 static real *
reference(real *x1, size_t n)
{
	ASL *asl = open_problem();
	real *ref = (real*)Malloc(n*sizeof(real));

	if (nerror_entry() ? values_at(asl, OWN_EW(asl), x1, ref)
			: call_at(asl, OWN_EW(asl), x1, ref, 1)) {
		nbad++;
		printf("MISMATCH error at the other point in a new copy\n");
		}
	ASL_free(&asl);
	return ref;
}

/* x1: every variable moved a little, inside its bounds. */
 static real *
other_point(ASL *asl, const real *x)
{
	int i;
	real d, *x1 = (real*)Malloc((n_var + 1)*sizeof(real));

	for (i = 0; i < n_var; i++) {
		d = 1e-3*(1. + fabs(x[i]));
		x1[i] = x[i] + d <= LUv[2*i+1] ? x[i] + d
			: fmax(LUv[2*i], x[i] - d);
		}
	return x1;
}

/* What the steps share: the problem, the workspace at x and, with ws2,
 * the one at x1. */
typedef struct State {
	ASL *asl;
	Ews *bad, *good;
	real *x, *x1, *r, *ref;
} State;

/* One call at x that must report the error; with ws2, the second
 * workspace evaluates x1 afterwards. */
 static void
step_x(State *s, int fresh, const char *what)
{
	if (!call_at(s->asl, s->bad, s->x, s->r, fresh))
		mismatch(what);
	if (s->good)
		check_other_point(s->asl, s->good, s->x1, s->r, s->ref,
			"in the second workspace");
}

/* Right after the call at x1, the call there again (the Hessian routines
 * without evaluations before them): the same results, and no evaluation
 * of a new point, which an error at x left pending would cause. */
 static void
again_at_x1(State *s)
{
	size_t nx = NXVAL(s->asl, s->bad);

	check_at_x1(s->asl, s->bad, s->x1, s->r, s->ref, 0,
		"at x1, second call");
	if (NXVAL(s->asl, s->bad) != nx)
		mismatch("at x1, second call: evaluated again");
}

 static void
run_steps(State *s)
{
	/* pfgh: the first Hessian call evaluates at the start point */
	step_x(s, !hessian_entry() || strcmp(reader, "pfgh"),
		"first call at x: no error");
	step_x(s, 0, "second call at x: no error");
	if (!other_routine(s->asl, s->bad, s->x, s->r))
		mismatch("other routine at x: no error");
	step_x(s, 0, "after another routine at x: no error");
	check_other_point(s->asl, s->bad, s->x1, s->r, s->ref,
		"at x1 after x");
	again_at_x1(s);
	step_x(s, 1, "back at x: no error");
	step_x(s, 0, "back at x, second call: no error");
	check_other_point(s->asl, s->bad, s->x1, s->r, s->ref,
		"at x1 again");
}

/* Option "xk" of the nerror entries, after the error: x was known
 * before the routine, so it must still be known.  objval of objective 0
 * and conval through the array x1 must work at x: the same errors and
 * values as a new copy at x.  Then xunknown. */
 static void
check_still_known(State *s)
{
	ASL *asl = open_problem();
	Ews *ew;
	real *r0 = (real*)Malloc((n_con + 2)*sizeof(real));
	int e0[2], e[2];
	size_t k, n = 1 + n_con;

	values_flags(asl, OWN_EW(asl), s->x, r0, e0);
	ASL_free(&asl);
	asl = s->asl;
	ew = s->bad;
	values_flags(asl, ew, s->x1, s->r, e);
	if (e[0] != e0[0] || e[1] != e0[1])
		mismatch("x known, another array: errors differ from x");
	for (k = 0; k < n; k++)
		if (!e[k > 0] && !e0[k > 0] && !(fabs(s->r[k] - r0[k])
				<= 1e-13*(1. + fabs(r0[k])))) {
			nbad++;
			printf("MISMATCH %s x known, another array [%d]: %.17g, "
				"new copy at x %.17g\n", entry_name[entry],
				(int)k, s->r[k], r0[k]);
			}
	XUNKNOWN();
	free(r0);
}

/* The entries wdobjgrd, wdcongrd (row 0) and wdjacval: the fixture
 * has an error at x only in a derivative.  Values at x with want_deriv
 * = 0 (objval of every objective, then conval: the last row handled is
 * the last one) must report none; then objgrd, congrd or jacval at x
 * with want_deriv restored must report the error.  With "xk" all of it
 * comes between xknowne(x) and xunknown; "xk0" sets want_deriv = 0
 * before xknowne already.  Then the call at x1 must give the results of
 * the new copy. */
 static void
run_wantderiv(State *s)
{
	ASL *asl = s->asl;
	Ews *ew = s->bad;
	fint ne = 0;
	int i, err = 0, wd;

	wd = WANTDERIV;
	if (known == 2)
		WANTDERIV = 0;
	if (known)
		XKNOWNE(s->x, &ne);
	err = ne != 0;
	WANTDERIV = 0;
	for (i = 0; i < n_obj; i++) {
		ne = 0;
		OBJVAL(i, s->x, &ne);
		err |= ne != 0;
		}
	ne = 0;
	if (n_con)
		CONVAL(s->x, s->r, &ne);
	WANTDERIV = wd;
	if (err | (ne != 0))
		mismatch("values at x, want_deriv = 0: error");
	if (!call_at(asl, ew, s->x, s->r, 1))
		mismatch("derivatives at x after values: no error");
	if (known)
		XUNKNOWN();
	check_other_point(asl, ew, s->x1, s->r, s->ref, "at x1 after x");
}

/* The nerror entries (comment at the top): the routine reports the
 * error at x, then the values at x1 are those of the new copy. */
 static void
run_nerror(State *s)
{
	ASL *asl = s->asl;
	Ews *ew = s->bad;
	fint ne = 0;
	size_t k, n = 1 + n_con;

	if (known) {
		XKNOWNE(s->x, &ne);
		if (ne)
			mismatch("xknowne at x: error");
		}
	/* hvcompd and hvcomps evaluate everything at a new x before they mark
	 * it known: the objectives first (errors ignored), so that the error
	 * of a constraint (drv_err: log at 0) comes while x is marked known */
	if (entry == HVCOMPDE || entry == HVCOMPSE)
		for (k = 0; k < (size_t)n_obj; k++) {
			ne = 0;
			OBJVAL((int)k, s->x, &ne);
			}
	if (!nerror_call(asl, ew, s->r))
		mismatch("at x: no error");
	if (known)
		check_still_known(s);
	if (values_at(asl, ew, s->x1, s->r))
		mismatch("values at x1: error");
	for (k = 0; k < n; k++)
		if (!(fabs(s->r[k] - s->ref[k])
				<= 1e-13*(1. + fabs(s->ref[k])))) {
			nbad++;
			printf("MISMATCH %s values at x1 after the error [%d]: "
				"%.17g, new copy %.17g\n", entry_name[entry],
				(int)k, s->r[k], s->ref[k]);
			}
}

 static int
parse_entry(const char *name)
{
	int k;

	for (k = 0; k < NENTRIES; k++)
		if (!strcmp(name, entry_name[k]))
			return k;
	fprintf(stderr, "unknown entry %s\n", name);
	exit(2);
	return -1;
}

 int
main(int argc, char **argv)
{
	ASL *asl;
	State s;
	size_t n;
	int i;

	if (argc < 4) {
		fprintf(stderr, "usage: erragain stub fg|fgh|pfgh|qp entry "
			"[ws2] [xk|xk0] [objrep]\n");
		return 2;
		}
	stub = argv[1];
	reader = argv[2];
	entry = parse_entry(argv[3]);
	for (i = 4; i < argc; i++)
		if (!strcmp(argv[i], "xk"))
			known = 1;
		else if (!strcmp(argv[i], "xk0") && entry >= WDOBJGRD)
			known = 2;
		else if (!strcmp(argv[i], "objrep"))
			rflags = ASL_obj_replace_ineq | ASL_obj_replace_eq;
		else if (!strcmp(argv[i], "ws2"))
			ws2 = 1;
		else {
			fprintf(stderr, "unknown option %s\n", argv[i]);
			return 2;
			}
	s.asl = asl = open_problem();
	s.x = X0;
	s.x1 = other_point(s.asl, s.x);
	n = n_var*(size_t)n_var + n_var + n_con + nzc + 1;
	s.r = (real*)Malloc(n*sizeof(real));
	s.ref = reference(s.x1, n);
	s.bad = OWN_EW(s.asl);
	s.good = 0;
#ifdef DERIVCHECK_ASL2
	if (ws2) {
		s.bad = ewalloc();
		s.good = ewalloc();
		}
#endif
	if (nerror_entry())
		run_nerror(&s);
	else if (entry >= WDOBJGRD)
		run_wantderiv(&s);
	else
		run_steps(&s);
	printf("erragain %s: %d mismatches\n", argv[3], nbad);
	free(s.r);
	free(s.ref);
	free(s.x1);
	ASL_free(&s.asl);
	return nbad ? 3 : 0;
}

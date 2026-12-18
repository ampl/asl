/* drvseq stub reader mode
 *
 * Call sequences of solver drivers that the other checkers do not use,
 * each compared with the plain calls on a second copy of the problem.
 *   reader: fg | fgh | pfgh
 *   mode "xknown": the functions and gradients between xknowne(x, &ne)
 *       and xunknown() equal the plain ones, called with x as the
 *       convention of xknown asks.  The same for conival and congrd,
 *       and for a Hessian asked for right after xknown(x) (pfgh); after
 *       xunknown() a new point stored in the same array is noticed;
 *       between xknown(x) and xunknown() the gradients may be asked
 *       for first.
 *   mode "xknown_ignore" (solvers library; fg and pfgh): the same
 *       with the library's debugging switch that makes xknown do
 *       nothing, plus calls with another array while x is known.
 *       Without the switch such calls work at the known x and ignore
 *       the array passed (orders 4 and 5 of mode "wantderiv" rely on
 *       it); with it, they must evaluate at the other array, so their
 *       results differ from those at x: that shows that the switch
 *       takes effect.  Status 0 if some of them differ and every other
 *       comparison agrees, 3 otherwise.  solvers2 drops the switch at
 *       its first evaluation at a new x (x0kind is reset), and with
 *       the switch on it does not recognise the first point, so the
 *       common expressions are not computed there: the mode is not
 *       registered for it.
 *   mode "xknownerr" [E]: a start point with evaluation errors.  After
 *       xknowne(x, &ne) every routine reports an error, or none,
 *       as a plain first call at that point does, twice, and gives the
 *       plain values where there is none.  With E, xknowne itself must
 *       report the error in a defined variable.  After xunknown()
 *       another point is evaluated as usual.
 *   mode "twice": a start point with evaluation errors and no xknown.
 *       Each routine is called twice at that point, the first call
 *       after a visit elsewhere; the second call must report the same
 *       error flag as the first (an error is not lost because the
 *       point was seen before), and the same values where none.
 *   mode "avals": the problem is read with A_vals allocated by the
 *       caller and Fortran = 1 (column-wise Jacobian with subscripts
 *       from 1), as the drivers of column-oriented solvers do.  The
 *       readers then build no Cgrad; the checker builds it for the
 *       nonlinear rows from that structure, and jacval with
 *       n_conjac = {0, nlc} fills exactly those entries; A_vals holds
 *       the coefficients of the linear rows.  This test pins that reader
 *       layout for callers that build Cgrad from the column arrays.
 *   mode "wantderiv": value calls with want_deriv = 0, as drivers make
 *       them for a solver's step that needs only function values, then
 *       derivatives at the same x with want_deriv restored.  They must
 *       equal those of a copy of the problem that was never asked for
 *       values only.  Six call orders, each on its own copy: (0) objval
 *       and conval, then objgrd and jacval; (1) as drivers of
 *       column-oriented solvers call their user functions, each between
 *       xknowne and xunknown: first the constraints and then the
 *       objectives, values only; then both again with values and
 *       derivatives; (2) conival of each row, then congrd of each row;
 *       (3) the objectives with derivatives wanted, so that x is first
 *       seen with them, then the constraints values only, then all
 *       derivatives; (4) values only after xknowne, then the
 *       derivatives before xunknown through an array holding another
 *       point: x is known, so the routines work at the known x and
 *       ignore that array, as the value routines ignore X; (5) as 4
 *       with an array holding x itself, on a copy whose variables 1
 *       and 2 are swapped through vmap after reading (at least 3
 *       variables), against the same calls without want_deriv = 0 on
 *       another permuted copy (a map made after reading is not followed
 *       by every part of the problem, so the plain calls are no
 *       reference).  Order 0 runs twice at each point (values only
 *       again after the derivatives there).  Orders 0-4 run at the
 *       start point (nothing evaluated before) and again at a second
 *       point after the derivatives at the first, order 5 at the start
 *       point only.  A point where the plain calls report an evaluation
 *       error gets the same orders 0-4 and order 6 (values with
 *       want_deriv = 0 after xknowne, ending on conval, then objgrd of
 *       each objective and congrd of each row, then xunknown) and
 *       order 9 (as 6, but the values end on
 *       objval and congrd of each row comes before objgrd: the
 *       derivatives of the constraints' defined variables are then
 *       computed first while x is known, after a value call of an
 *       objective), each on its own copy: every objgrd, jacval and congrd must report an
 *       error, or none, as the first call at that point after a visit
 *       elsewhere does on another copy, and give its values where it
 *       reports none (a derivative error is reported for the functions
 *       that use the failing expression, and only for them).  Two more
 *       orders run at a point without errors and are checked the same
 *       way: (7) conval, conival of each row with want_deriv = 0, then
 *       jacval; (8) conival of each row, conval with want_deriv = 0,
 *       then congrd of each row.  A value call with want_deriv = 0 may
 *       overwrite partials kept from a call with derivatives (a
 *       constant-base power writes 0): the derivative call after it
 *       must see that they are no longer valid.
 *   mode "conjac": a start point where row m > 0 reports an evaluation
 *       error and the rows before it do not.  conval of rows 0..m-1
 *       (n_conjac = {0, m}), conval of all rows with want_deriv = 0,
 *       which ends at the error, then jacval and congrd of rows
 *       0..m-1 with derivatives (on another copy congrd alone): they
 *       must equal the first calls at that point.  The value call may
 *       overwrite partials of rows 0..m-1 before the error ends it, so
 *       the derivative calls must not rely on the first conval.
 *   mode "reuse" ko kc kr (solvers2, fg): values with want_deriv = 0,
 *       then derivatives at the same x, each sequence on a new copy:
 *       objval and objgrd of each objective, conival and congrd of each
 *       row, conval and congrd of each row, conval and jacval.  The
 *       derivatives must equal the plain ones, and the derivative
 *       routine must evaluate the function again exactly when its
 *       letter in ko (objectives) or kc (rows) is 'e' (an evaluation
 *       that skipped partial derivatives), not when it is 'r' (reused);
 *       jacval runs conval again if any row is 'e'.  kr gives the same
 *       for the ranges of shared defined variables (all functions, the
 *       constraints only, the objectives only) after all value calls:
 *       'e' if they are left marked for computing again.
 * The comparisons are exact up to 1e-13 (1 + |value|): the same code
 * computes both sides.
 * Exit status: 0 = agreement, 3 = a difference or an evaluation error,
 * 2 = usage error.  Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include <string.h>
#include "asl.h"

static const char *stub, *reader;
static int nbad;

 static void
read_stub(ASL *asl, FILE *nl)
{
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
}

/* A copy of the problem, its start point in *x0; with avals, read as a
 * column-oriented driver does (caller's A_vals, Fortran subscripts). */
 static ASL *
open_problem(int avals, real **x0)
{
	ASL *asl = ASL_alloc(strcmp(reader, "fg") ? strcmp(reader, "fgh")
		? ASL_read_pfgh : ASL_read_fgh : ASL_read_fg);
	FILE *nl = jac0dim((char*)stub, (fint)strlen(stub));

	X0 = (real*)Malloc((n_var + 1)*sizeof(real));
	if (avals) {
		A_vals = (real*)Malloc((nzc + 1)*sizeof(real));
		Fortran = 1;
		}
	read_stub(asl, nl);
	*x0 = X0;
	return asl;
}

 static void
differ(const char *what, int i, int j, real got, real expected)
{
	if (fabs(got - expected) <= 1e-13*(1. + fabs(expected)))
		return;
	nbad++;
	printf("MISMATCH %s[%d,%d]: %.17g, plain calls %.17g\n", what, i, j,
		got, expected);
}

 static void
failed(const char *what, fint ne)
{
	if (ne) {
		nbad++;
		printf("MISMATCH %s: evaluation error\n", what);
		}
}

/* Size of a record of evaluate(): objectives, constraint bodies,
 * objective gradients, Jacobian. */
 static size_t
record_size(ASL *asl)
{
	return n_obj + n_con + (size_t)n_obj*n_var + nzc + 1;
}

/* Everything at x into r; gradients before the values if gfirst > 0,
 * values only if gfirst < 0. */
 static void
evaluate(ASL *asl, real *x, real *r, int gfirst)
{
	fint ne = 0;
	int i, pass;
	real *c = r + n_obj, *g = c + n_con, *J = g + (size_t)n_obj*n_var;

	for (pass = 0; pass < 2; pass++) {
		if (pass == gfirst || (gfirst < 0 && !pass)) {
			for (i = 0; i < n_obj && !ne; i++)
				r[i] = objval(i, x, &ne);
			if (n_con && !ne)
				conval(x, c, &ne);
			}
		else if (gfirst >= 0) {
			for (i = 0; i < n_obj && !ne; i++)
				objgrd(i, x, g + (size_t)i*n_var, &ne);
			if (n_con && !ne)
				jacval(x, J, &ne);
			}
		}
	failed("evaluation", ne);
}

 static void
compare_records(ASL *asl, const char *what, real *r, real *ref)
{
	size_t k, n = record_size(asl) - 1;

	for (k = 0; k < n; k++)
		differ(what, (int)k, 0, r[k], ref[k]);
}

/* A second point: every variable moved a little, inside its bounds. */
 static void
second_point(ASL *asl, const real *x, real *x1)
{
	int i;
	real d;

	for (i = 0; i < n_var; i++) {
		d = 1e-3*(1. + fabs(x[i]));
		if (x[i] + d <= LUv[2*i+1])
			x1[i] = x[i] + d;
		else
			x1[i] = fmax(LUv[2*i], x[i] - d);
		}
}

/* conival and congrd of every row at x against a record of evaluate(). */
 static void
compare_rows(ASL *asl, const char *what, real *x, real *ref)
{
	cgrad *cg;
	fint ne = 0;
	int i;
	real *c = ref + n_obj, *G, *J = c + n_con + (size_t)n_obj*n_var;

	G = (real*)Malloc((n_var + 1)*sizeof(real));
	for (i = 0; i < n_con && !ne; i++) {
		differ(what, i, -1, conival(i, x, &ne), c[i]);
		if (!ne)
			congrd(i, x, G, &ne);
		for (cg = Cgrad[i]; cg && !ne; cg = cg->next)
			differ(what, i, cg->varno, G[cg->varno], J[cg->goff]);
		}
	failed(what, ne);
	free(G);
}

/* The dense Hessian of the Lagrangian with weight 1 for the first
 * objective and multipliers 1, 2, ..; not for fg_read. */
 static void
hessian(ASL *asl, real *H)
{
	int i;
	real *ow, *y;

	ow = (real*)Malloc((n_obj + n_con + 2)*sizeof(real));
	y = ow + n_obj + 1;
	for (i = 0; i < n_obj; i++)
		ow[i] = i == 0;
	for (i = 0; i < n_con; i++)
		y[i] = i + 1;
	fullhes(H, n_var, -1, n_obj ? ow : 0, n_con ? y : 0);
	free(ow);
}

/* A Hessian asked for right after xknown(x), with no evaluation in
 * between, against the one after plain evaluations (both at x). */
 static void
hessian_after_xknown(ASL *asl, ASL *plain, real *x, real *ref)
{
	int i, n = n_var;
	real *H, *Hp;

	if (strcmp(reader, "pfgh"))	/* fullhes needs pfgh_read */
		return;
	H = (real*)Malloc(2*((size_t)n*n + 1)*sizeof(real));
	Hp = H + (size_t)n*n + 1;
	evaluate(plain, x, ref, 0);
	hessian(plain, Hp);
	xknown(x);
	hessian(asl, H);
	xunknown();
	for (i = 0; i < n*n; i++)
		differ("Hessian right after xknown", i/n, i%n, H[i], Hp[i]);
	free(H);
}

/* The values of the record ref (at x) as the routines give them for the
 * array x1 while x is known: the linear terms move to x1. */
 static void
linear_terms_at(ASL *asl, real *ref, const real *x, const real *x1)
{
	cgrad *cg;
	int i;
	ograd *og;

	for (i = 0; i < n_obj; i++)
		for (og = Ograd[i]; og; og = og->next)
			ref[i] += og->coef*(x1[og->varno] - x[og->varno]);
	for (i = 0; i < n_con; i++)
		for (cg = Cgrad[i]; cg; cg = cg->next)
			ref[n_obj + i] += cg->coef*(x1[cg->varno] - x[cg->varno]);
}

/* Set by mode "xknown_ignore": the library's switch is put on. */
static int ignore_xknown;

 static void
set_ignore(ASL *asl)
{
	if (!ignore_xknown)
		return;
#ifdef DERIVCHECK_ASL2
	asl->i.Ew0->x0kind |= ASL_xknown_ignore;
#else
	asl->i.xknown_ignore = 1;
#endif
}

/* Mismatches of the calls that got the other array while x was known. */
static int nbad_other;

 static void
mode_xknown(void)
{
	real *r, *ref, *ref1, *x, *x1, *xp;
	ASL *asl = open_problem(0, &x), *plain = open_problem(0, &xp);
	fint ne = 0;
	int nb;
	size_t rs = record_size(asl);

	r = (real*)Malloc((3*rs + n_var)*sizeof(real));
	ref = r + rs;
	ref1 = ref + rs;
	x1 = ref1 + rs;
	second_point(asl, x, x1);
	set_ignore(asl);

	evaluate(plain, xp, ref, 0);
	xknowne(x, &ne);
	failed("xknowne", ne);
	evaluate(asl, x, r, 0);
	compare_records(asl, "between xknowne and xunknown", r, ref);
	compare_rows(asl, "rows while x is known", x, ref);
	/* The switch check only: with xknown in force the routines would
	 * keep the nonlinear parts of x and move the linear terms. */
	memcpy(ref1, ref, rs*sizeof(real));
	linear_terms_at(plain, ref1, xp, x1);
	if (ignore_xknown) {
		nb = nbad;
		evaluate(asl, x1, r, 0);
		compare_records(asl, "other array while x is known", r, ref1);
		compare_rows(asl, "rows, other array while x is known", x1,
			ref1);
		nbad_other += nbad - nb;
		}
	xunknown();

	/* the same array with a new point: not "known" any more */
	memcpy(x, x1, n_var*sizeof(real));
	evaluate(plain, x1, ref, 0);
	evaluate(asl, x, r, 0);
	compare_records(asl, "new point after xunknown", r, ref);

	memcpy(x, xp, n_var*sizeof(real));
	evaluate(plain, xp, ref, 0);
	xknown(x);
	if (ignore_xknown) {
		nb = nbad;
		evaluate(asl, x1, r, 1);
		compare_records(asl,
			"gradients first after xknown, other array", r, ref1);
		nbad_other += nbad - nb;
		}
	evaluate(asl, x, r, 1);
	xunknown();
	compare_records(asl, "gradients first after xknown", r, ref);
	if (!ignore_xknown)
		hessian_after_xknown(asl, plain, x, ref);
}

/* Number of routines evaluate_each() calls. */
 static int
routine_count(ASL *asl)
{
	return 2*n_obj + 2*(n_con > 0);
}

/* Makes the next call at x a call at a new point. */
 static void
visit(ASL *asl, real *other)
{
	fint ne = 0;

	if (!other)
		return;
	if (n_obj)
		objval(0, other, &ne);
	else
		conival(0, other, &ne);
}

/* Every routine at x with its own error flag (err[k] for routine k:
 * objval and objgrd of each objective, conval, jacval); the results in
 * a record of evaluate().  With another point given, each routine is
 * the first call at x after a visit there: the reference (mode "twice"
 * checks that later calls at x report the same errors). */
 static void
evaluate_each(ASL *asl, real *x, real *r, int *err, real *other)
{
	fint ne;
	int i, k = 0;
	real *c = r + n_obj, *g = c + n_con, *J = g + (size_t)n_obj*n_var;

	for (i = 0; i < n_obj; i++) {
		visit(asl, other);
		ne = 0;
		r[i] = objval(i, x, &ne);
		err[k++] = ne != 0;
		visit(asl, other);
		ne = 0;
		objgrd(i, x, g + (size_t)i*n_var, &ne);
		err[k++] = ne != 0;
		}
	if (!n_con)
		return;
	visit(asl, other);
	ne = 0;
	conval(x, c, &ne);
	err[k++] = ne != 0;
	visit(asl, other);
	ne = 0;
	jacval(x, J, &ne);
	err[k++] = ne != 0;
}

/* The error flags equal; the values where the plain call had none. */
 static void
compare_each(ASL *asl, const char *what, real *r, int *err, real *ref,
	int *referr)
{
	int i, k = 0;
	size_t j, n, start = 0;

	for (i = 0; i < routine_count(asl); i++) {
		if (err[i] != referr[i]) {
			nbad++;
			printf("MISMATCH %s, routine %d: error flag %d, "
				"plain call %d\n", what, i, err[i], referr[i]);
			}
		}
	/* the parts of the record in the order of the routines */
	for (i = 0; i < n_obj; i++) {
		if (!referr[k++])
			differ(what, i, -1, r[i], ref[i]);
		start = n_obj + n_con + (size_t)i*n_var;
		for (j = 0; j < (size_t)n_var && !referr[k]; j++)
			differ(what, i, (int)j, r[start + j], ref[start + j]);
		k++;
		}
	if (!n_con)
		return;
	for (j = 0, start = n_obj; j < (size_t)n_con && !referr[k]; j++)
		differ(what, (int)j, -2, r[start + j], ref[start + j]);
	k++;
	n = nzc;
	start = n_obj + n_con + (size_t)n_obj*n_var;
	for (j = 0; j < n && !referr[k]; j++)
		differ(what, (int)j, -3, r[start + j], ref[start + j]);
}

 static void
mode_xknownerr(int expect_error)
{
	real *r, *ref, *x, *x1, *xp;
	ASL *asl = open_problem(0, &x), *plain = open_problem(0, &xp);
	fint ne = 0;
	int *err, *referr, nr = routine_count(asl), nerr = 0, k;

	r = (real*)Malloc((2*record_size(asl) + n_var)*sizeof(real));
	ref = r + record_size(asl);
	x1 = ref + record_size(asl);
	err = (int*)Malloc(2*(nr + 1)*sizeof(int));
	referr = err + nr + 1;
	second_point(asl, x, x1);

	evaluate_each(plain, xp, ref, referr, x1);
	for (k = 0; k < nr; k++)
		nerr += referr[k];
	if (!nerr) {
		nbad++;
		printf("MISMATCH no evaluation error at the start point\n");
		}
	xknowne(x, &ne);
	if ((ne != 0) != expect_error) {
		nbad++;
		printf("MISMATCH xknowne: error flag %d, expected %d\n",
			(int)ne, expect_error);
		}
	evaluate_each(asl, x, r, err, 0);
	compare_each(asl, "after xknowne", r, err, ref, referr);
	evaluate_each(asl, x, r, err, 0);
	compare_each(asl, "after xknowne, second time", r, err, ref, referr);
	xunknown();

	evaluate(plain, x1, ref, 0);
	evaluate(asl, x1, r, 0);
	compare_records(asl, "another point after xunknown", r, ref);
}

/* Each routine twice at the start point: the second call (no visit
 * elsewhere in between) against the first. */
 static void
mode_twice(void)
{
	real *r, *ref, *x, *x1;
	ASL *asl = open_problem(0, &x);
	int *err, *referr, nr = routine_count(asl), nerr = 0, k;

	r = (real*)Malloc((2*record_size(asl) + n_var)*sizeof(real));
	ref = r + record_size(asl);
	x1 = ref + record_size(asl);
	err = (int*)Malloc(2*(nr + 1)*sizeof(int));
	referr = err + nr + 1;
	second_point(asl, x, x1);
	evaluate_each(asl, x, ref, referr, x1);
	for (k = 0; k < nr; k++)
		nerr += referr[k];
	if (!nerr) {
		nbad++;
		printf("MISMATCH no evaluation error at the start point\n");
		}
	/* evaluate_each without a visit: every call is a second one */
	evaluate_each(asl, x, r, err, 0);
	compare_each(asl, "second call at the point", r, err, ref, referr);
}

/* The plain Jacobian at the start point as a full matrix (row-major). */
 static real *
plain_jacobian(void)
{
	real *D, *J, *x;
	ASL *asl = open_problem(0, &x);
	cgrad *cg;
	fint ne = 0;
	int i;

	J = (real*)Malloc((nzc + 1)*sizeof(real));
	D = (real*)Malloc(((size_t)n_con*n_var + 1)*sizeof(real));
	memset(D, 0, (size_t)n_con*n_var*sizeof(real));
	jacval(x, J, &ne);
	failed("plain jacval", ne);
	for (i = 0; i < n_con; i++)
		for (cg = Cgrad[i]; cg; cg = cg->next)
			D[(size_t)i*n_var + cg->varno] = J[cg->goff];
	return D;
}

/* Cgrad for the nonlinear rows from the column-wise structure, as a
 * column-oriented driver builds it (the readers build none when the
 * caller supplies A_vals): entry number k of the rows below nlc, in
 * column order, gets goff = k, and its linear coefficient moves from
 * A_vals to coef.  Returns the number of such entries. */
 static int
nonlinear_cgrad(ASL *asl)
{
	cgrad *cg, **cgx;
	int j, k, n = 0;

	Cgrad = (cgrad**)M1zapalloc((nlc + 1)*sizeof(cgrad*));
	for (j = 0; j < n_var; j++)
		for (k = A_colstarts[j] - 1; k < A_colstarts[j+1] - 1; k++) {
			if (A_rownos[k] > nlc)
				continue;
			cgx = Cgrad + A_rownos[k] - 1;
			cg = (cgrad*)M1alloc(sizeof(cgrad));
			cg->next = *cgx;
			*cgx = cg;
			cg->varno = j;
			cg->coef = A_vals[k];
			cg->goff = n++;
			A_vals[k] = 0.;
			}
	return n;
}

/* The column-wise structure against the full matrix D: A_vals in the
 * linear rows, G (numbered by nonlinear_cgrad) in the nonlinear ones. */
 static void
compare_columns(ASL *asl, real *G, real *D)
{
	int i, j, k, n = 0;

	for (j = 0; j < n_var; j++)
		for (k = A_colstarts[j] - 1; k < A_colstarts[j+1] - 1; k++) {
			i = A_rownos[k] - 1;
			if (i < 0 || i >= n_con) {
				nbad++;
				printf("MISMATCH A_rownos[%d] = %d\n", k, i + 1);
				}
			else if (i < nlc)
				differ("jacval, nonlinear rows", i, j, G[n++],
					D[(size_t)i*n_var + j]);
			else
				differ("A_vals, linear rows", i, j, A_vals[k],
					D[(size_t)i*n_var + j]);
			}
}

 static void
mode_avals(void)
{
	real *c, *D = plain_jacobian(), *G, *x;
	ASL *asl = open_problem(1, &x);
	fint ne = 0;
	int k, n;

	if (A_colstarts[0] != 1 || A_colstarts[n_var] != nzc + 1) {
		nbad++;
		printf("MISMATCH A_colstarts: %d .. %d, expected 1 .. %d\n",
			(int)A_colstarts[0], (int)A_colstarts[n_var], nzc + 1);
		return;
		}
	n = nonlinear_cgrad(asl);
	G = (real*)Malloc((n + 1 + n_con)*sizeof(real));
	c = G + n + 1;
	for (k = 0; k <= n; k++)
		G[k] = 777.;
	n_conjac[0] = 0;
	n_conjac[1] = nlc;
	if (nlc) {	/* drivers ask for the bodies first */
		conval(x, c, &ne);
		failed("conval, nonlinear rows", ne);
		jacval(x, G, &ne);
		failed("jacval, nonlinear rows", ne);
		}
	compare_columns(asl, G, D);
	differ("entry after the nonlinear block", n, 0, G[n], 777.);
}

/* Every routine of evaluate() without an evaluation error at x. */
 static int
point_ok(ASL *asl, real *x, real *r)
{
	fint ne = 0;
	int i;
	real *c = r + n_obj, *g = c + n_con, *J = g + (size_t)n_obj*n_var;

	for (i = 0; i < n_obj && !ne; i++) {
		r[i] = objval(i, x, &ne);
		if (!ne)
			objgrd(i, x, g + (size_t)i*n_var, &ne);
		}
	if (n_con && !ne)
		conval(x, c, &ne);
	if (n_con && !ne)
		jacval(x, J, &ne);
	return !ne;
}

/* The objectives (values, or with gradients) of call order 1, between
 * xknowne and xunknown as a driver's objective function calls them. */
 static void
user_objectives(ASL *asl, real *x, real *r, int derivs)
{
	fint ne = 0;
	int i;
	real *g = r + n_obj + n_con;

	xknowne(x, &ne);
	for (i = 0; i < n_obj && !ne; i++) {
		r[i] = objval(i, x, &ne);
		if (derivs && !ne)
			objgrd(i, x, g + (size_t)i*n_var, &ne);
		}
	xunknown();
	failed("objective function", ne);
}

/* The same for the constraint function of call order 1. */
 static void
user_constraints(ASL *asl, real *x, real *r, int derivs)
{
	fint ne = 0;
	real *c = r + n_obj, *J = c + n_con + (size_t)n_obj*n_var;

	if (!n_con)
		return;
	xknowne(x, &ne);
	if (!ne)
		conval(x, c, &ne);
	if (derivs && !ne)
		jacval(x, J, &ne);
	xunknown();
	failed("constraint function", ne);
}

/* Call order 2: conival of every row with want_deriv = 0, then congrd
 * of every row with want_deriv restored, against the record ref. */
 static void
rows_without_derivs(ASL *asl, const char *what, real *x, real *ref)
{
	cgrad *cg;
	fint ne = 0;
	int i, wd = want_deriv;
	real *c = ref + n_obj, *G, *J = c + n_con + (size_t)n_obj*n_var;

	G = (real*)Malloc((n_var + 1)*sizeof(real));
	want_deriv = 0;
	for (i = 0; i < n_con && !ne; i++)
		differ(what, i, -1, conival(i, x, &ne), c[i]);
	want_deriv = wd;
	for (i = 0; i < n_con && !ne; i++) {
		congrd(i, x, G, &ne);
		for (cg = Cgrad[i]; cg && !ne; cg = cg->next)
			differ(what, i, cg->varno, G[cg->varno], J[cg->goff]);
		}
	failed(what, ne);
	free(G);
}

/* Call order 4: values with want_deriv = 0 (only if nowd) after
 * xknowne, then gradients and Jacobian with want_deriv restored, still
 * before xunknown, through another array y = x + shift: x is known, so
 * they must be those at x. */
 static void
known_other_array(ASL *asl, real *x, real *r, real *y, real shift, int nowd)
{
	fint ne = 0;
	int i, wd = want_deriv;
	real *c = r + n_obj, *g = c + n_con, *J = g + (size_t)n_obj*n_var;

	for (i = 0; i < n_var; i++)
		y[i] = x[i] + shift;
	xknowne(x, &ne);
	if (nowd)
		want_deriv = 0;
	for (i = 0; i < n_obj && !ne; i++)
		r[i] = objval(i, x, &ne);
	if (n_con && !ne)
		conval(x, c, &ne);
	want_deriv = wd;
	for (i = 0; i < n_obj && !ne; i++)
		objgrd(i, y, g + (size_t)i*n_var, &ne);
	if (n_con && !ne)
		jacval(y, J, &ne);
	xunknown();
	failed("known x, other array", ne);
}

/* Call order 3: the objectives with derivatives wanted (so x is first
 * seen with them), then the constraint bodies with want_deriv = 0,
 * then all derivatives with want_deriv restored. */
 static void
first_with_derivs(ASL *asl, real *x, real *r)
{
	fint ne = 0;
	int i, wd = want_deriv;

	for (i = 0; i < n_obj && !ne; i++)
		r[i] = objval(i, x, &ne);
	want_deriv = 0;
	if (n_con && !ne)
		conval(x, r + n_obj, &ne);
	want_deriv = wd;
	failed("values", ne);
	evaluate(asl, x, r, 1);
}

/* Call order k (see mode "wantderiv") at x; ref: plain calls at x;
 * y: scratch array of n_var. */
 static void
order_at(ASL *asl, int k, const char *what, real *x, real *r, real *ref,
	real *y)
{
	int pass, wd = want_deriv;

	switch(k) {
	  case 0:	/* twice: the second time values only at a point */
			/* whose derivatives are already computed */
		for (pass = 0; pass < 2; pass++) {
			want_deriv = 0;
			evaluate(asl, x, r, -1);	/* values only */
			want_deriv = wd;
			evaluate(asl, x, r, 1);		/* gradients first */
			compare_records(asl, what, r, ref);
			}
		return;
	  case 2:
		rows_without_derivs(asl, what, x, ref);
		return;
	  case 3:
		first_with_derivs(asl, x, r);
		break;
	  case 4:
		known_other_array(asl, x, r, y, 1., 1);
		break;
	  case 5:	/* the same values in another array */
		known_other_array(asl, x, r, y, 0., 1);
		break;
	  default:
		want_deriv = 0;
		user_constraints(asl, x, r, 0);
		user_objectives(asl, x, r, 0);
		want_deriv = wd;
		user_constraints(asl, x, r, 1);
		user_objectives(asl, x, r, 1);
	  }
	compare_records(asl, what, r, ref);
}

/* Error points of mode "wantderiv".  The derivative routines: objgrd
 * of objective i (routine i), jacval (n_obj, if n_con), congrd of row
 * i (n_obj + 1 + i); their results and error flags. */
typedef struct {
	real *g, *J, *G;	/* n_obj*n_var, nzc, n_con*n_var */
	real *c;		/* n_con: conval's results, not checked */
	int *err;
	} Derivs;

 static Derivs *
derivs_alloc(ASL *asl)
{
	Derivs *d = (Derivs*)Malloc(sizeof(Derivs));
	size_t n = (size_t)(n_obj + n_con)*n_var + nzc + n_con + 1;

	d->g = (real*)Malloc(n*sizeof(real));
	d->J = d->g + (size_t)n_obj*n_var;
	d->G = d->J + nzc;
	d->c = d->G + (size_t)n_con*n_var;
	d->err = (int*)Malloc((n_obj + n_con + 2)*sizeof(int));
	return d;
}

/* Derivative routine k at the array x (see Derivs). */
 static void
deriv_call(ASL *asl, int k, real *x, Derivs *d)
{
	fint ne = 0;

	if (k < n_obj)
		objgrd(k, x, d->g + (size_t)k*n_var, &ne);
	else if (k == n_obj)
		jacval(x, d->J, &ne);
	else
		congrd(k - n_obj - 1, x, d->G + (size_t)(k-n_obj-1)*n_var,
			&ne);
	d->err[k] = ne != 0;
}

/* The reference: each derivative routine as the first call at x after
 * a visit to x1, on the plain copy. */
 static void
derivs_first(ASL *asl, real *x, real *x1, Derivs *d)
{
	int k;

	for (k = 0; k <= n_obj + n_con; k++)
		if (k != n_obj || n_con) {
			visit(asl, x1);
			deriv_call(asl, k, x, d);
			}
}

/* Routine k at the array xa (x, or another array while x is known)
 * against the reference: the error flag, and the results where neither
 * call reports an error. */
 static void
deriv_check(ASL *asl, const char *what, int k, real *xa, Derivs *d,
	Derivs *ref)
{
	cgrad *cg;
	int i, j;
	size_t o;

	deriv_call(asl, k, xa, d);
	if (d->err[k] != ref->err[k]) {
		nbad++;
		printf("MISMATCH %s, error point, routine %d: error flag %d, "
			"first call %d\n", what, k, d->err[k], ref->err[k]);
		}
	if (d->err[k] || ref->err[k])
		return;
	if (k < n_obj)
		for (j = 0; j < n_var; j++)
			differ(what, k, j, d->g[(size_t)k*n_var + j],
				ref->g[(size_t)k*n_var + j]);
	else if (k == n_obj)
		for (j = 0; j < nzc; j++)
			differ(what, -3, j, d->J[j], ref->J[j]);
	else {
		i = k - n_obj - 1;
		o = (size_t)i*n_var;
		for (cg = Cgrad[i]; cg; cg = cg->next)
			differ(what, i, cg->varno, d->G[o + cg->varno],
				ref->G[o + cg->varno]);
		}
}

/* The call orders of error_point (comment at the top), one step per
 * character: 0 and 1 set want_deriv to 0 and back; k xknowne, u
 * xunknown; v objval of every objective, c conval, i conival of every
 * row (errors of these ignored); g objgrd of every objective, j jacval,
 * r congrd of every row, each checked by deriv_check; G and J as g and
 * j through the array y (x + 1), while x is known. */
static const char *err_orders[] = { "0vc1gjvc0vc1gjvc", "0kcukvu1kcjukvgu",
	"0i1r", "v0c1gjvc", "k0vc1GJu", 0, "0kvc1gru", "c0i1j", "i0c1r",
	"0kcv1rgu" };

 static void
order_at_error(ASL *asl, int k, const char *what, real *x, real *y,
	Derivs *d, Derivs *ref)
{
	const char *s;
	fint ne;
	int i, wd = want_deriv;

	for (i = 0; i < n_var; i++)
		y[i] = x[i] + 1.;
	for (s = err_orders[k]; *s; s++) {
		ne = 0;
		switch(*s) {
		  case '0': want_deriv = 0; break;
		  case '1': want_deriv = wd; break;
		  case 'k': xknowne(x, &ne); break;
		  case 'u': xunknown(); break;
		  case 'v':
			for (i = 0; i < n_obj; i++, ne = 0)
				objval(i, x, &ne);
			break;
		  case 'c': if (n_con) conval(x, d->c, &ne); break;
		  case 'i':
			for (i = 0; i < n_con; i++, ne = 0)
				conival(i, x, &ne);
			break;
		  case 'g': case 'G':
			for (i = 0; i < n_obj; i++)
				deriv_check(asl, what, i, *s == 'G' ? y : x, d,
					ref);
			break;
		  case 'j': case 'J':
			if (n_con)
				deriv_check(asl, what, n_obj, *s == 'J' ? y : x,
					d, ref);
			break;
		  case 'r':
			for (i = 0; i < n_con; i++)
				deriv_check(asl, what, n_obj + 1 + i, x, d, ref);
		  }
		}
	want_deriv = wd;
}

/* The orders of err_orders listed in ks (digits) at the point x, each
 * on a new copy, against the first calls on the plain copy (visits to
 * the point other): at an error point orders 0-4, 6 and 9, at a point
 * without errors orders 7 and 8. */
 static void
error_point(ASL *plain, const char *where, real *x, real *other, real *y,
	const char *ks)
{
	static const char *name[10] = { "values, then derivatives",
		"driver order", "rows", "first with derivatives",
		"known x, other array", 0, "known x, values only",
		"conival values only between conval and jacval",
		"conval values only between conival and congrd",
		"known x, values only, rows first" };
	ASL *asl = plain;
	Derivs *d, *ref = derivs_alloc(plain);
	real *x0;
	char what[96];
	int k;

	derivs_first(plain, x, other, ref);
	for (; *ks; ks++) {
		k = *ks - '0';
		asl = open_problem(0, &x0);
		d = derivs_alloc(asl);
		snprintf(what, sizeof(what), "%s, %s", name[k], where);
		order_at_error(asl, k, what, x, y, d, ref);
		}
}

/* The first of two adjacent variables that open_permuted swaps, or 0 if
 * there is no such pair.  Evaluations copy x[i] to the cell vmap[i] only
 * for the first x0len/sizeof(real) variables (the nonlinear ones): both
 * variables must lie below that bound or both above it.  A swap across
 * it leaves the cell of a nonlinear variable never written, and the
 * evaluations read uninitialized memory (in a freshly read problem, the
 * memory of a problem freed before).  Variable 0 is not moved. */
 static int
swap_first(ASL *asl)
{
	int j = x0len/sizeof(real) == 2 ? 2 : 1;

	return j + 1 < n_var ? j : 0;
}

/* A copy of the problem with variables j and j+1 (swap_first) swapped
 * through vmap after reading, vmap[0] = 0 (so that solvers2 keeps Lastx
 * in w). */
 static ASL *
open_permuted(real **x0)
{
	ASL *asl = open_problem(0, x0);
	int *vm = get_vcmap_ASL(asl, ASL_Sufkind_var);
	int j = swap_first(asl);

	vm[j] = j + 1;
	vm[j + 1] = j;
	return asl;
}

/* Order 4 with an array holding the same x (order 5) on a permuted
 * copy, against the same calls without want_deriv = 0 on another
 * permuted copy.  (A map made after reading is not followed by every
 * part of the problem, so plain calls are not a valid reference.) */
 static void
permuted_known(real *r, real *ref, real *y)
{
	ASL *asl, *plain;
	real *x, *x1;

	plain = open_permuted(&x1);	/* only to test the point */
	if (!point_ok(plain, x1, ref))
		return;
	plain = open_permuted(&x1);	/* the same calls as asl's */
	/* objgrd leaves the entry of a variable that the map moves out of */
	/* the objective unset: zero both records first */
	memset(ref, 0, record_size(plain)*sizeof(real));
	memset(r, 0, record_size(plain)*sizeof(real));
	known_other_array(plain, x1, ref, y, 0., 0);
	asl = open_permuted(&x);
	order_at(asl, 5, "known x, permuted variables", x, r, ref, y);
}

 static void
mode_wantderiv(void)
{
	static const char *what[5][2] = {
		{ "values, then derivatives", "same, second point" },
		{ "driver order", "driver order, second point" },
		{ "rows", "rows, second point" },
		{ "first with derivatives", "same, second point" },
		{ "known x, other array", "same, second point" } };
	real *r, *ref, *ref1, *x, *x1, *xp, *y;
	ASL *asl, *plain;
	int k, ok0, ok1;
	size_t rs;

	asl = plain = open_problem(0, &xp);
	rs = record_size(plain);

	r = (real*)Malloc((3*rs + 2*n_var)*sizeof(real));
	ref = r + rs;
	ref1 = ref + rs;
	x1 = ref1 + rs;
	y = x1 + n_var;
	second_point(plain, xp, x1);
	/* orders 0-5 (and 7, 8) where the plain calls give no error; at a
	 * point with an error (some fixtures have one at the start point),
	 * the derivative routines one by one (error_point) */
	if ((ok0 = point_ok(plain, xp, ref)))
		evaluate(plain, xp, ref, 0);
	if ((ok1 = point_ok(plain, x1, ref1)))
		evaluate(plain, x1, ref1, 0);
	if (!ok0 && !ok1) {
		nbad++;
		printf("MISMATCH no point without evaluation errors\n");
		}
	for (k = 0; k < 5; k++) {
		asl = open_problem(0, &x);
		if (ok0)
			order_at(asl, k, what[k][0], x, r, ref, y);
		if (ok1)
			order_at(asl, k, what[k][1], x1, r, ref1, y);
		}
	error_point(plain, "start point", xp, x1, y, ok0 ? "78" : "0123469");
	error_point(plain, "second point", x1, xp, y, ok1 ? "78" : "0123469");
	if (swap_first(asl))
		permuted_known(r, ref, y);
}

/* The number of leading rows that evaluate at x without an error (the
 * first row whose conival reports one). */
 static int
rows_without_error(ASL *asl, real *x)
{
	fint ne = 0;
	int m;

	for (m = 0; m < n_con; m++) {
		conival(m, x, &ne);
		if (ne)
			break;
		}
	return m;
}

/* jacval (if jac) and congrd of rows 0..m-1 at x into J and G (n_con
 * rows of n_var), with n_conjac = {0, m}; their error flag. */
 static int
first_rows_derivs(ASL *asl, int m, int jac, real *x, real *J, real *G)
{
	fint ne = 0;
	int i;

	n_conjac[0] = 0;
	n_conjac[1] = m;
	if (jac)
		jacval(x, J, &ne);
	for (i = 0; i < m && !ne; i++)
		congrd(i, x, G + (size_t)i*n_var, &ne);
	return ne != 0;
}

/* The entries of rows 0..m-1 in J (if jac) and G against the reference
 * Jr, Gr. */
 static void
compare_first_rows(ASL *asl, const char *what, int m, int jac, real *J,
	real *G, real *Jr, real *Gr)
{
	cgrad *cg;
	int i;
	size_t o;

	for (i = 0; i < m; i++) {
		o = (size_t)i*n_var;
		for (cg = Cgrad[i]; cg; cg = cg->next) {
			if (jac)
				differ(what, i, cg->varno, J[cg->goff],
					Jr[cg->goff]);
			differ(what, i, cg->varno, G[o + cg->varno],
				Gr[o + cg->varno]);
			}
		}
}

/* Mode "conjac": at the start point x, rows 0..m-1 evaluate without an
 * error and row m reports one (m from the plain copy).  conval of rows
 * 0..m-1 with derivatives (n_conjac = {0, m}); conval of all rows with
 * want_deriv = 0, which must end at row m's error; then, with
 * n_conjac = {0, m} again and want_deriv restored, jacval and congrd of
 * each of those rows (and on another copy congrd alone).  They must equal
 * the first calls at x on the plain copy after a visit elsewhere.  The
 * value call may skip partials of rows 0..m-1 (a constant-base power
 * writes 0 there with want_deriv = 0), and its error must not leave the
 * first conval's record that every row of n_conjac was evaluated with
 * them. */
 static void
mode_conjac(void)
{
	ASL *asl, *plain;
	fint ne;
	int jac, m, wd;
	real *G, *Gr, *J, *Jr, *c, *x, *x1;

	plain = asl = open_problem(0, &x);
	if ((m = rows_without_error(plain, x)) == 0 || m == n_con) {
		nbad++;
		printf("MISMATCH need an error in a row other than row 0\n");
		return;
		}
	c = (real*)Malloc((n_con + 2*(nzc + (size_t)n_con*n_var) + n_var)
		*sizeof(real));
	J = c + n_con;
	Jr = J + nzc;
	G = Jr + nzc;
	Gr = G + (size_t)n_con*n_var;
	x1 = Gr + (size_t)n_con*n_var;
	second_point(plain, x, x1);
	visit(plain, x1);
	if (first_rows_derivs(plain, m, 1, x, Jr, Gr)) {
		nbad++;
		printf("MISMATCH plain calls: evaluation error in rows 0..%d\n",
			m - 1);
		free(c);
		return;
		}
	wd = want_deriv;
	for (jac = 1; jac >= 0; jac--) {
		asl = open_problem(0, &x);
		ne = 0;
		n_conjac[0] = 0;
		n_conjac[1] = m;
		conval(x, c, &ne);
		failed("conval of the rows without errors", ne);
		n_conjac[1] = n_con;
		want_deriv = 0;
		conval(x, c, &ne);
		want_deriv = wd;
		if (!ne) {
			nbad++;
			printf("MISMATCH conval of all rows: no error\n");
			}
		failed(jac ? "jacval, congrd after the error"
			: "congrd after the error",
			first_rows_derivs(asl, m, jac, x, J, G));
		compare_first_rows(asl, jac ? "jacval, congrd after the error"
			: "congrd after the error", m, jac, J, G, Jr, Gr);
		}
	free(c);
}

#ifdef DERIVCHECK_ASL2
/* Mode "reuse" (solvers2, fg_read): the evaluation counts of the
 * derivative routines after values with want_deriv = 0 (EvalStats of
 * the problem's workspace).  Expected outcomes, one letter per function
 * ('r': reused, 'e': evaluated again, '-' for none): ko for the
 * objectives, kc for the constraints, kr for the ranges of shared
 * defined variables (those of all functions, of the constraints only,
 * of the objectives only: 'e' if the value calls left the range marked
 * for computing again). */

#define Stats (asl->i.Ew0->stats)

/* An outcome against the expected letter (extra: evaluations that the
 * derivative routine added). */
 static void
count_check(const char *what, int i, int extra, int expected)
{
	if (extra == (expected == 'e'))
		return;
	nbad++;
	printf("MISMATCH %s %d: %d more evaluations, expected %s\n", what, i,
		extra, expected == 'e' ? "1" : "none");
}

/* objgrd of each objective after objval with want_deriv = 0, each on a
 * new copy, against the plain copy's gradients g at x. */
 static void
reuse_objectives(ASL *plain, const char *ko, real *g)
{
	ASL *asl = plain;
	fint ne = 0;
	int i, j, k;
	real *G, *x;

	G = (real*)Malloc((n_var + 1)*sizeof(real));
	for (i = 0; i < n_obj; i++) {
		asl = open_problem(0, &x);
		want_deriv = 0;
		objval(i, x, &ne);
		want_deriv = 1;
		k = Stats.objval;
		objgrd(i, x, G, &ne);
		count_check("objgrd after objval, objective", i,
			Stats.objval - k, ko[i]);
		for (j = 0; j < n_var; j++)
			differ("objgrd after objval", i, j, G[j],
				g[(size_t)i*n_var + j]);
		}
	failed("objectives", ne);
	free(G);
}

/* congrd of row i (or of each row, i < 0) after conival of row i (or
 * conval, i < 0) with want_deriv = 0 on a new copy, against the plain
 * copy's Jacobian J at x. */
 static void
reuse_rows(ASL *plain, int i, const char *kc, real *J)
{
	ASL *asl = plain;
	cgrad *cg;
	fint ne = 0;
	int i1, k;
	real *c, *G, *x;

	asl = open_problem(0, &x);
	c = (real*)Malloc((n_con + n_var)*sizeof(real));
	G = c + n_con;
	want_deriv = 0;
	if (i >= 0)
		conival(i, x, &ne);
	else
		conval(x, c, &ne);
	want_deriv = 1;
	for (i1 = i < 0 ? 0 : i; i1 < (i < 0 ? n_con : i + 1); i1++) {
		k = Stats.conival;
		congrd(i1, x, G, &ne);
		count_check(i < 0 ? "congrd after conval, row"
			: "congrd after conival, row", i1, Stats.conival - k,
			kc[i1]);
		for (cg = Cgrad[i1]; cg; cg = cg->next)
			differ("congrd", i1, cg->varno, G[cg->varno],
				J[cg->goff]);
		}
	failed("rows", ne);
	free(c);
}

/* jacval after conval with want_deriv = 0: conval runs again for all
 * rows if one of them is 'e' in kc. */
 static void
reuse_jacobian(ASL *plain, const char *kc, real *Jp)
{
	ASL *asl = plain;
	fint ne = 0;
	int i, k;
	real *c, *J, *x;

	asl = open_problem(0, &x);
	c = (real*)Malloc((n_con + nzc + 1)*sizeof(real));
	J = c + n_con;
	want_deriv = 0;
	conval(x, c, &ne);
	want_deriv = 1;
	k = Stats.conval;
	jacval(x, J, &ne);
	count_check("jacval after conval, rows", n_con, Stats.conval - k,
		strchr(kc, 'e') ? 'e' : 'r');
	for (i = 0; i < nzc; i++)
		differ("jacval after conval", -3, i, J[i], Jp[i]);
	failed("jacval", ne);
	free(c);
}

/* The ranges of shared defined variables that all value calls with
 * want_deriv = 0 at x leave marked for computing again. */
 static void
reuse_ranges(ASL *plain, const char *kr)
{
	static int bit[3] = { ASL_noderiv_x, ASL_noderiv_c, ASL_noderiv_o };
	ASL *asl = plain;
	fint ne = 0;
	int i;
	real *c, *x;

	asl = open_problem(0, &x);
	c = (real*)Malloc((n_con + 1)*sizeof(real));
	want_deriv = 0;
	for (i = 0; i < n_obj; i++)
		objval(i, x, &ne);
	if (n_con)
		conval(x, c, &ne);
	want_deriv = 1;
	for (i = 0; i < 3; i++)
		if (((asl->i.Ew0->x0kind & bit[i]) != 0) != (kr[i] == 'e')) {
			nbad++;
			printf("MISMATCH range %d of shared defined variables: "
				"%smarked for computing again\n", i,
				kr[i] == 'e' ? "not " : "");
			}
	failed("ranges", ne);
	free(c);
}

 static void
mode_reuse(const char *ko, const char *kc, const char *kr)
{
	ASL *asl, *plain;
	int i;
	real *r, *x;

	asl = plain = open_problem(0, &x);
	if (strcmp(reader, "fg") || (int)strlen(ko) != (n_obj ? n_obj : 1)
	 || (int)strlen(kc) != (n_con ? n_con : 1) || strlen(kr) != 3) {
		nbad++;
		printf("MISMATCH reuse needs fg and one letter per function\n");
		return;
		}
	r = (real*)Malloc(record_size(plain)*sizeof(real));
	evaluate(plain, x, r, 0);
	reuse_objectives(plain, ko, r + n_obj + n_con);
	if (n_con) {
		for (i = 0; i < n_con; i++)
			reuse_rows(plain, i, kc, r + n_obj + n_con
				+ (size_t)n_obj*n_var);
		reuse_rows(plain, -1, kc, r + n_obj + n_con
			+ (size_t)n_obj*n_var);
		reuse_jacobian(plain, kc, r + n_obj + n_con
			+ (size_t)n_obj*n_var);
		}
	reuse_ranges(plain, kr);
}
#endif /* DERIVCHECK_ASL2 */

 int
main(int argc, char **argv)
{
	if (argc < 4) {
		fprintf(stderr, "usage: drvseq stub reader "
			"xknown|xknown_ignore|xknownerr [E]|twice|avals|wantderiv|"
			"conjac|reuse ko kc kr\n");
		return 2;
		}
	stub = argv[1];
	reader = argv[2];
	if (!strcmp(argv[3], "xknown"))
		mode_xknown();
	else if (!strcmp(argv[3], "xknown_ignore")) {
		ignore_xknown = 1;
		mode_xknown();
		printf("drvseq xknown_ignore: %d mismatches, %d with the "
			"other array\n", nbad, nbad_other);
		/* the other array must differ, nothing else may */
		return nbad_other && nbad == nbad_other ? 0 : 3;
		}
	else if (!strcmp(argv[3], "xknownerr"))
		mode_xknownerr(argc > 4 && argv[4][0] == 'E');
	else if (!strcmp(argv[3], "twice"))
		mode_twice();
	else if (!strcmp(argv[3], "avals"))
		mode_avals();
	else if (!strcmp(argv[3], "wantderiv"))
		mode_wantderiv();
	else if (!strcmp(argv[3], "conjac"))
		mode_conjac();
#ifdef DERIVCHECK_ASL2
	else if (!strcmp(argv[3], "reuse") && argc > 6)
		mode_reuse(argv[4], argv[5], argv[6]);
#endif
	else
		return 2;
	printf("drvseq %s: %d mismatches\n", argv[3], nbad);
	return nbad ? 3 : 0;
}

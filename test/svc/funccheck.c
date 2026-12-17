/* funccheck stub reader mode [files]
 *
 * Imported functions.  The functions are part of this program and are
 * registered by its own funcadd(), which the readers call: no shared
 * library is loaded.  (A solver links funcadd1.c from the library
 * instead, which loads the libraries named by AMPLFUNC or "-i".)
 *   xexpy(a, b) = a*exp(b)
 *   quad3(a, b, c) = a*b + b*c^2
 *   sel(name, a) = a^2 for name "sq", a^3 for "cube": a string argument
 *   fval(a) = a^2, an error for a < 0
 *   fder(a) = a^2, no first derivative at a = 0
 *   fhes(a) = a^2, no second derivative at a = 0
 * Each returns its first and second partial derivatives when asked.
 *   reader: fg | fgh | pfgh
 *   mode "eval" twin [exp]: the fixture against "twin", the same model
 *       with every call replaced by the expression the function
 *       computes: objectives, constraints, gradients, the Jacobian and
 *       (fgh, pfgh) Hessian-vector products at two points; with "exp",
 *       the values at the start point against AMPL's for the twin.
 *       Each function called must have been asked for first
 *       derivatives, and with fgh and pfgh for second ones.
 *   mode "err" (fixture func_err): at the start point objective 0 has
 *       an error (fval), objective 1 a value and no gradient (fder),
 *       objective 2 a value and a gradient but no Hessian (fhes); the
 *       constraint has none.  At another point all are defined and
 *       have the values and gradients of the formulas above.
 *   mode "errexit": objval of objective 0 with a null nerror; the
 *       library must end the program with the function's message.
 *   mode "missing" (fixture func_missing): with ASL_return_read_err
 *       the reader returns ASL_readerr_unavail.
 *   mode "missingok": with ASL_allow_missing_funcs the reader reads
 *       the file, the constraint is evaluated and the objective that
 *       calls the function reports an error (fg only: asl.h documents
 *       the flag for fg_read).
 *   mode "missingexit": a plain read; the library must end the program
 *       with a message that names the function.
 * Tolerance 1e-9 (1 + |value|).
 * Exit status: 0 = agreement, 3 = a difference, 2 = usage error,
 * 1 = from the library (errexit, missingexit).
 * Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include <string.h>
#include "asl.h"

/* Calls of each function: all, with derivs, with hes (funcinfo). */
typedef struct Calls { const char *name; int n, nd, nh; } Calls;
static Calls calls[] = { {"xexpy"}, {"quad3"}, {"sel"}, {"fval"}, {"fder"},
	{"fhes"} };

 static void
count(arglist *al)
{
	Calls *c = (Calls*)al->funcinfo;

	c->n++;
	c->nd += al->derivs != 0;
	c->nh += al->hes != 0;
}

/* hes holds the upper triangle by columns: (0,0), (0,1), (1,1), .. */
 static real
xexpy(arglist *al)
{
	real a = al->ra[0], e = exp(al->ra[1]);

	count(al);
	if (al->derivs) {
		al->derivs[0] = e;
		al->derivs[1] = a*e;
		}
	if (al->hes) {
		al->hes[0] = 0.;
		al->hes[1] = e;
		al->hes[2] = a*e;
		}
	return a*e;
}

 static real
quad3(arglist *al)
{
	real a = al->ra[0], b = al->ra[1], c = al->ra[2];

	count(al);
	if (al->derivs) {
		al->derivs[0] = b;
		al->derivs[1] = a + c*c;
		al->derivs[2] = 2.*b*c;
		}
	if (al->hes) {
		memset(al->hes, 0, 6*sizeof(real));
		al->hes[1] = 1.;	/* (a, b) */
		al->hes[4] = 2.*c;	/* (b, c) */
		al->hes[5] = 2.*b;	/* (c, c) */
		}
	return a*b + b*c*c;
}

/* at[i] >= 0: argument i is the number ra[at[i]]; at[i] < 0: it is the
 * string sa[-(at[i] + 1)]. */
 static real
sel(arglist *al)
{
	const char *name;
	int cube;
	real a;

	count(al);
	if (al->n != 2 || al->at[0] >= 0 || al->at[1] < 0) {
		al->Errmsg = "sel: expected a name and a number";
		return 0.;
		}
	name = al->sa[-(al->at[0] + 1)];
	a = al->ra[al->at[1]];
	cube = !strcmp(name, "cube");
	if (!cube && strcmp(name, "sq")) {
		al->Errmsg = "sel: unknown name";
		return 0.;
		}
	if (al->derivs)
		al->derivs[al->at[1]] = cube ? 3.*a*a : 2.*a;
	if (al->hes)
		al->hes[0] = cube ? 6.*a : 2.;
	return cube ? a*a*a : a*a;
}

/* a^2 with the derivatives; the callers add their errors.  A message
 * that starts with ' means "no first derivatives", with " "no second
 * derivatives"; any other one is an error of the function itself. */
 static real
square(arglist *al)
{
	real a = al->ra[0];

	count(al);
	if (al->derivs)
		al->derivs[0] = 2.*a;
	if (al->hes)
		al->hes[0] = 2.;
	return a*a;
}

 static real
fval(arglist *al)
{
	if (al->ra[0] < 0.)
		al->Errmsg = "fval: negative argument";
	return square(al);
}

 static real
fder(arglist *al)
{
	if (al->derivs && al->ra[0] == 0.)
		al->Errmsg = "'fder: no derivative at 0";
	return square(al);
}

 static real
fhes(arglist *al)
{
	if (al->hes && al->ra[0] == 0.)
		al->Errmsg = "\"fhes: no second derivative at 0";
	return square(al);
}

/* Called by the readers (func_add), in place of the library's funcadd
 * that loads shared libraries. */
const char *ix_details_ASL[] = {0};

 void
funcadd(AmplExports *ae)
{
	static rfunc f[] = { xexpy, quad3, sel, fval, fder, fhes };
	static int nargs[] = { 2, 3, 2, 1, 1, 1 };
	int i;

	for (i = 0; i < 6; i++)
		(*ae->Addfunc)(calls[i].name, f[i],
			i == 2 ? FUNCADD_STRING_ARGS : 0, nargs[i], &calls[i],
			ae);	/* "addfunc" in a function library */
}

static const char *reader;
static int nbad;

/* Reads stub; *status gets the reader's return value. */
 static ASL *
open_problem(const char *stub, int flags, int *status)
{
	ASL *asl = ASL_alloc(strcmp(reader, "fg") ? strcmp(reader, "fgh")
		? ASL_read_pfgh : ASL_read_fgh : ASL_read_fg);
	FILE *nl = jac0dim((char*)stub, (fint)strlen(stub));
	int rc;

	X0 = (real*)Malloc((n_var + 1)*sizeof(real));
	if (!strcmp(reader, "fg"))
		rc = fg_read(nl, flags);
#ifndef DERIVCHECK_ASL2	/* solvers2 declares fgh_read without defining it */
	else if (!strcmp(reader, "fgh"))
		rc = fgh_read(nl, flags);
#endif
	else if (!strcmp(reader, "pfgh"))
		rc = pfgh_read(nl, flags);
	else {
		fprintf(stderr, "reader %s not available\n", reader);
		exit(2);
		}
	if (status)
		*status = rc;
	return asl;
}

 static void
differ(const char *what, int i, int j, real got, real expected)
{
	if (fabs(got - expected) <= 1e-9*(1. + fabs(expected)))
		return;
	nbad++;
	printf("MISMATCH %s[%d,%d]: %.17g, expected %.17g\n", what, i, j,
		got, expected);
}

 static void
bad(const char *what, int i)
{
	nbad++;
	printf("MISMATCH %s (%d)\n", what, i);
}

/* Everything at x as full arrays in r: objectives, constraint bodies,
 * objective gradients, the Jacobian (row-major), and for the readers
 * with Hessians the Hessian of the Lagrangian (weights 1, 2, .. and
 * multipliers 0.5, 1, ..) by products with the unit vectors. */
 static size_t
record_size(ASL *asl)
{
	return n_obj + n_con + (size_t)(n_obj + n_con + n_var)*n_var + 1;
}

 static void
hessian(ASL *asl, real *H)
{
	int i, j, n = n_var;
	real *ow, *p, *y;

	ow = (real*)Malloc((n_obj + n_con + n + 3)*sizeof(real));
	y = ow + n_obj + 1;
	p = y + n_con + 1;
	for (i = 0; i < n_obj; i++)
		ow[i] = i + 1;
	for (i = 0; i < n_con; i++)
		y[i] = 0.5*(i + 1);
	for (j = 0; j < n; j++) {
		memset(p, 0, n*sizeof(real));
		p[j] = 1.;
		hvcomp(H + (size_t)j*n, p, -1, n_obj ? ow : 0, n_con ? y : 0);
		}
	free(ow);
}

 static void
evaluate(ASL *asl, real *x, real *r)
{
	cgrad *cg;
	fint ne = 0;
	int i, n = n_var;
	real *c = r + n_obj, *g = c + n_con, *D = g + (size_t)n_obj*n;
	real *J = (real*)Malloc((nzc + 1)*sizeof(real));

	memset(r, 0, record_size(asl)*sizeof(real));
	for (i = 0; i < n_obj && !ne; i++) {
		r[i] = objval(i, x, &ne);
		if (!ne)
			objgrd(i, x, g + (size_t)i*n, &ne);
		}
	if (n_con && !ne) {
		conval(x, c, &ne);
		if (!ne)
			jacval(x, J, &ne);
		}
	for (i = 0; i < n_con && !ne; i++)
		for (cg = Cgrad[i]; cg; cg = cg->next)
			D[(size_t)i*n + cg->varno] = J[cg->goff];
	if (ne)
		bad("evaluation error", (int)ne);
	else if (strcmp(reader, "fg"))
		hessian(asl, D + (size_t)n_con*n);
	free(J);
}

/* AMPL's values at the start point: lines "f i value", "c i value". */
 static void
compare_exp(ASL *asl, const char *expfile, const real *r)
{
	char kind;
	FILE *f = fopen(expfile, "r");
	int i, n = 0;
	double v;

	if (!f) {
		bad("cannot open the file of expected values", 0);
		return;
		}
	while (fscanf(f, " %c %d %lf", &kind, &i, &v) == 3) {
		if (i < 0 || i >= (kind == 'f' ? n_obj : n_con))
			bad("index in the file of expected values", i);
		else
			differ(kind == 'f' ? "AMPL's objective"
				: "AMPL's constraint body", i, 0,
				r[kind == 'f' ? i : n_obj + i], v);
		n++;
		}
	fclose(f);
	if (n != n_obj + n_con)
		bad("number of expected values", n);
}

 static void
second_point(ASL *asl, const real *x, real *x1)
{
	int i;
	real d;

	for (i = 0; i < n_var; i++) {
		d = 0.07*(1. + fabs(x[i]));
		x1[i] = x[i] + d <= LUv[2*i+1] ? x[i] + d : x[i] - d;
		}
}

/* A function was called, and every function called was asked for the
 * derivatives the reader can use. */
 static void
check_calls(void)
{
	int k, n = 0;

	for (k = 0; k < 3; k++) {	/* xexpy, quad3, sel */
		if (!calls[k].n)
			continue;
		n++;
		printf("%s: called, first derivatives %s, second %s\n",
			calls[k].name, calls[k].nd ? "asked" : "not asked",
			calls[k].nh ? "asked" : "not asked");
		if (!calls[k].nd || (!calls[k].nh && strcmp(reader, "fg")))
			bad("function not asked for its derivatives", k);
		}
	if (!n)
		bad("no function was called", 0);
}

/* The twin must have the variables in the same order (AMPL orders
 * them by the way they enter the model): the same counts, start values
 * and bounds; the fixtures give every variable its own start value. */
 static int
same_layout(ASL *asl, ASL *eq)
{
	int i;

	if (n_var != eq->i.n_var_ || n_con != eq->i.n_con_
	 || n_obj != eq->i.n_obj_)
		return 0;
	for (i = 0; i < n_var; i++)
		if (X0[i] != eq->i.X0_[i] || LUv[2*i] != eq->i.LUv_[2*i]
		 || LUv[2*i+1] != eq->i.LUv_[2*i+1])
			return 0;
	return 1;
}

 static void
mode_eval(const char *stub, const char *twin, const char *expfile)
{
	ASL *asl = open_problem(stub, 0, 0), *eq = open_problem(twin, 0, 0);
	int pass;
	real *r, *ref, *x;
	size_t k, n = record_size(asl);

	if (!same_layout(asl, eq)) {
		bad("the twin has other sizes or orders its variables "
			"differently", 0);
		return;
		}
	r = (real*)Malloc((2*n + n_var)*sizeof(real));
	ref = r + n;
	x = ref + n;
	memcpy(x, X0, n_var*sizeof(real));
	for (pass = 0; pass < 3; pass++) {	/* start, other, start */
		evaluate(asl, x, r);
		evaluate(eq, x, ref);
		for (k = 0; k < n - 1; k++)
			differ(pass == 1 ? "other point" : "start point", (int)k,
				0, r[k], ref[k]);
		if (!pass && expfile)
			compare_exp(asl, expfile, r);
		if (pass == 1)
			memcpy(x, X0, n_var*sizeof(real));
		else
			second_point(asl, X0, x);
		}
	check_calls();
}

static Jmp_buf jb;

/* 1 if the Hessian-vector product of objective no at the current point
 * reports an error (by a jump: hvcomp has no nerror). */
 static int
hessian_fails(ASL *asl, int no)
{
	volatile int jumped = 0;
	real *hv = (real*)Malloc(2*(n_var + 1)*sizeof(real)), *p = hv + n_var;
	int i;

	for (i = 0; i < n_var; i++)
		p[i] = 1.;
	err_jmp = &jb;
	if (setjmp(jb.jb))
		jumped = 1;
	else
		hvcomp(hv, p, no, 0, 0);
	err_jmp = 0;
	free(hv);
	return jumped;
}

 static void
expect_flag(const char *what, int i, fint ne, int expected)
{
	if ((ne != 0) != expected) {
		nbad++;
		printf("MISMATCH %s %d: error flag %d, expected %d\n", what,
			i, (int)ne, expected);
		}
}

/* func_err at its start point (x, y, z) = (-1, 0, 0). */
 static void
errors_at_start(ASL *asl)
{
	/* objval and objgrd of o1 (fval), o2 (fder), o3 (fhes) */
	static const int val_err[3] = { 1, 0, 0 }, grd_err[3] = { 1, 1, 0 };
	fint ne;
	int i;
	real c, G[3];

	for (i = 0; i < 3; i++) {
		ne = 0;
		objval(i, X0, &ne);
		expect_flag("objval", i, ne, val_err[i]);
		ne = 0;
		objgrd(i, X0, G, &ne);
		expect_flag("objgrd", i, ne, grd_err[i]);
		}
	ne = 0;
	conval(X0, &c, &ne);
	expect_flag("conval", 0, ne, 0);
	differ("conval at the start point", 0, 0, c, -1.);
	if (strcmp(reader, "fg")) {
		ne = 0;
		objgrd(2, X0, G, &ne);
		expect_flag("hvcomp", 2, hessian_fails(asl, 2), 1);
		}
}

/* func_err at (0.5, 0.25, 2): o1 = x^2 + y, o2 = y^2 + z^2,
 * o3 = z^2 + x*y, with their gradients. */
 static void
values_elsewhere(ASL *asl)
{
	static real x[3] = { 0.5, 0.25, 2. };
	static const real f[3] = { 0.5, 4.0625, 4.125 };
	static const real g[3][3] = { { 1., 1., 0. }, { 0., 0.5, 4. },
		{ 0.25, 0.5, 4. } };
	fint ne = 0;
	int i, j;
	real G[3];

	for (i = 0; i < 3; i++) {
		differ("objval at the other point", i, 0, objval(i, x, &ne),
			f[i]);
		objgrd(i, x, G, &ne);
		for (j = 0; j < 3; j++)
			differ("objgrd at the other point", i, j, G[j], g[i][j]);
		}
	expect_flag("the other point", 0, ne, 0);
	if (strcmp(reader, "fg"))
		expect_flag("hvcomp at the other point", 2,
			hessian_fails(asl, 2), 0);
}

 static void
mode_err(const char *stub)
{
	ASL *asl = open_problem(stub, 0, 0);

	if (n_var != 3 || n_obj != 3 || n_con != 1) {
		bad("not the fixture func_err", n_var);
		return;
		}
	errors_at_start(asl);
	values_elsewhere(asl);
	errors_at_start(asl);
}

 static void
mode_missing(const char *stub)
{
	int rc;

	open_problem(stub, ASL_return_read_err, &rc);
	if (rc != ASL_readerr_unavail)
		bad("return value of the reader, expected ASL_readerr_unavail",
			rc);
}

 static void
mode_missingok(const char *stub)
{
	int rc;
	ASL *asl = open_problem(stub, ASL_allow_missing_funcs, &rc);
	fint ne = 0;
	real c;

	if (rc)
		bad("return value with ASL_allow_missing_funcs", rc);
	conval(X0, &c, &ne);
	expect_flag("conval", 0, ne, 0);
	differ("conval", 0, 0, c, 1.3*exp(0.7));
	ne = 0;
	objval(0, X0, &ne);
	expect_flag("objval", 0, ne, 1);
}

 int
main(int argc, char **argv)
{
	ASL *asl;
	const char *mode;

	if (argc < 4 || (!strcmp(argv[3], "eval") && argc < 5)) {
		fprintf(stderr, "usage: funccheck stub reader "
			"eval twin [exp]|err|errexit|missing|missingok|"
			"missingexit\n");
		return 2;
		}
	reader = argv[2];
	mode = argv[3];
	if (!strcmp(mode, "eval"))
		mode_eval(argv[1], argv[4], argc > 5 ? argv[5] : 0);
	else if (!strcmp(mode, "err"))
		mode_err(argv[1]);
	else if (!strcmp(mode, "missing"))
		mode_missing(argv[1]);
	else if (!strcmp(mode, "missingok"))
		mode_missingok(argv[1]);
	else if (!strcmp(mode, "errexit")) {
		asl = open_problem(argv[1], 0, 0);
		objval(0, X0, 0);
		bad("objval returned", 0);
		}
	else if (!strcmp(mode, "missingexit")) {
		open_problem(argv[1], 0, 0);
		bad("the reader returned", 0);
		}
	else
		return 2;
	printf("funccheck %s: %d mismatches\n", mode, nbad);
	return nbad ? 3 : 0;
}

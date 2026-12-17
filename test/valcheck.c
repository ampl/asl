/* valcheck stub reader [mode [expfile]]
 *
 * Function values at the start point of an .nl file against values
 * computed outside the library.
 *   reader:  f | fg | fgh | pfgh
 *   mode:    d = default (want_derivs = 1), n = want_derivs = 0
 *            (functions only, as a solver without derivatives reads),
 *            c = read with ASL_no_linear_cc_rhs_adjust (the bodies of
 *            complementarity constraints keep their constant terms),
 *            h = pfgh only: as a solver that reads without X0 and calls
 *            sphes first (it evaluates at x = 0; solvers2 cleared n_var
 *            entries of a Lastx with room for the nonlinear variables
 *            only, over the numbers of the expressions); the values are
 *            checked afterwards at the start point
 *   expfile: default "stub.exp": lines "f i value" (objective i) and
 *            "c i value" (body of constraint i), numbered from 0, written
 *            with the model by AMPL (see gen/gen_fixtures.py)
 * Every objective and constraint of the file must have a line, and
 * |value - expected| <= 1e-9 (1 + |expected|).
 * The values are evaluated with objval and conval, then again, one
 * constraint at a time, with conival.  f_read provides no evaluation
 * routines: its values are computed here from the linear terms it
 * delivers (Ograd, Cgrad) and objconst.
 * Exit status: 0 = agreement, 3 = mismatch or evaluation error,
 * 2 = usage error.  Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include "asl.h"
#include <string.h>

static ASL *asl;
static int nbad;

 static int
reader_code(const char *s)
{
	if (!strcmp(s, "f"))
		return ASL_read_f;
	if (!strcmp(s, "fg"))
		return ASL_read_fg;
	if (!strcmp(s, "fgh"))
		return ASL_read_fgh;
	if (!strcmp(s, "pfgh"))
		return ASL_read_pfgh;
	fprintf(stderr, "unknown reader %s\n", s);
	exit(2);
	return 0;
}

 static void
read_stub(FILE *nl, int rd, int flags)
{
	switch(rd) {
	  case ASL_read_f:	f_read(nl, flags);	break;
	  case ASL_read_fg:	fg_read(nl, flags);	break;
#ifndef DERIVCHECK_ASL2	/* solvers2 declares fgh_read without defining it */
	  case ASL_read_fgh:	fgh_read(nl, flags);	break;
#endif
	  case ASL_read_pfgh:	pfgh_read(nl, flags);	break;
	  default:
		fprintf(stderr, "reader not available in this library\n");
		exit(2);
	  }
}

 static void
compare(const char *what, int i, real got, real expected)
{
	real tol = 1e-9 * (1. + fabs(expected));

	if (fabs(got - expected) <= tol)
		return;
	nbad++;
	printf("MISMATCH %s %d: got %.17g, expected %.17g\n", what, i, got,
		expected);
}

/* Expected values: exp[0..n_obj-1] objectives, then constraints. */
 static real *
load_expected(const char *name)
{
	FILE *f;
	char key[8];
	double v;
	int i, n = n_obj + n_con;
	real *e = (real*)Malloc((n + 1)*sizeof(real));
	char *seen = (char*)Malloc(n + 1);

	memset(seen, 0, n + 1);
	if (!(f = fopen(name, "r"))) {
		fprintf(stderr, "cannot open %s\n", name);
		exit(2);
		}
	while(fscanf(f, "%7s %d %lf", key, &i, &v) == 3) {
		if (key[0] == 'c')
			i += n_obj;
		else if (key[0] != 'f' || i >= n_obj)
			i = -1;
		if (i < 0 || i >= n) {
			fprintf(stderr, "bad line in %s\n", name);
			exit(2);
			}
		e[i] = v;
		seen[i] = 1;
		}
	fclose(f);
	for(i = 0; i < n; i++)
		if (!seen[i]) {
			fprintf(stderr, "%s has no value for %s %d\n", name,
				i < n_obj ? "f" : "c", i < n_obj ? i : i - n_obj);
			exit(2);
			}
	free(seen);
	return e;
}

 static void
check_values(real *x, real *e)
{
	fint ne;
	int i;
	real *c = (real*)Malloc((n_con + 1)*sizeof(real));
	real t;

	for(i = 0; i < n_obj; i++) {
		ne = 0;
		t = objval(i, x, &ne);
		if (ne)
			printf("MISMATCH objval %d: evaluation error\n", i), nbad++;
		else
			compare("objval", i, t, e[i]);
		}
	ne = 0;
	if (n_con)
		conval(x, c, &ne);
	if (ne)
		printf("MISMATCH conval: evaluation error\n"), nbad++;
	else for(i = 0; i < n_con; i++)
		compare("conval", i, c[i], e[n_obj + i]);
	for(i = 0; i < n_con; i++) {
		ne = 0;
		t = conival(i, x, &ne);
		if (ne)
			printf("MISMATCH conival %d: evaluation error\n", i), nbad++;
		else
			compare("conival", i, t, e[n_obj + i]);
		}
	free(c);
}

/* Mode h: the start point is kept in x and X0 dropped, as if the file
 * had been read without X0; then sphes is the first evaluation call.
 * An evaluation error at x = 0 (log(0)) ends it; what it cleared stays. */
 static void
hessian_first(real *x)
{
	Jmp_buf jb;
	fint nz;
	int i, nobj = n_con ? -1 : 0;
	real *volatile H = 0;	/* set after setjmp */
	real *y = (real*)Malloc((n_con + 1)*sizeof(real));

	memcpy(x, X0, n_var*sizeof(real));
	X0 = 0;
	for(i = 0; i < n_con; i++)
		y[i] = 1.;
	err_jmp1 = &jb;
	if (!setjmp(jb.jb)) {
		nz = sphsetup(nobj, 0, n_con > 0, 0);
		H = (real*)Malloc((nz + 1)*sizeof(real));
		sphes(H, nobj, 0, n_con ? y : 0);
		}
	err_jmp1 = 0;
	xunknown();
	free(H);
	free(y);
}

/* Values of a linear problem from the data f_read delivers. */
 static void
check_linear(real *x, real *e)
{
	cgrad *cg;
	int i;
	ograd *og;
	real t;

	for(i = 0; i < n_obj; i++) {
		t = objconst(i);
		for(og = Ograd[i]; og; og = og->next)
			t += og->coef * x[og->varno];
		compare("objective", i, t, e[i]);
		}
	for(i = 0; i < n_con; i++) {
		t = 0.;
		for(cg = Cgrad[i]; cg; cg = cg->next)
			t += cg->coef * x[cg->varno];
		compare("constraint", i, t, e[n_obj + i]);
		}
}

 int
main(int argc, char **argv)
{
	FILE *nl;
	char expname[1024];
	int flags = 0, rd;
	real *e, *x;

	if (argc < 3) {
		fprintf(stderr, "usage: %s stub reader [mode [expfile]]\n", argv[0]);
		return 2;
		}
	rd = reader_code(argv[2]);
	asl = ASL_alloc(rd);
	nl = jac0dim(argv[1], (fint)strlen(argv[1]));
	if (argc > 3 && argv[3][0] == 'n')
		want_derivs = 0;
	if (argc > 3 && argv[3][0] == 'c')
		flags = ASL_no_linear_cc_rhs_adjust;
	X0 = (real*)Malloc((n_var + 1)*sizeof(real));
	read_stub(nl, rd, flags);
	if (argc > 4)
		snprintf(expname, sizeof(expname), "%s", argv[4]);
	else
		snprintf(expname, sizeof(expname), "%s.exp", argv[1]);
	e = load_expected(expname);
	x = X0;
	if (argc > 3 && argv[3][0] == 'h') {
		if (rd != ASL_read_pfgh) {
			fprintf(stderr, "mode h needs reader pfgh\n");
			return 2;
			}
		x = (real*)Malloc((n_var + 1)*sizeof(real));
		hessian_first(x);
		}
	if (rd == ASL_read_f)
		check_linear(x, e);
	else
		check_values(x, e);
	printf("%s %s: %d objectives, %d constraints, %d mismatches\n",
		argv[1], argv[2], n_obj, n_con, nbad);
	return nbad ? 3 : 0;
}

/* nldump stub reader [key=value ...]
 *
 * What a reader delivers to its caller, in a form independent of the
 * storage layout the caller asked for, one item per line:
 *   options k o1 .. ok [vbtol v]  the options of the header's first line
 *   sizes  the header counts (Hooking Your Solver to AMPL, Table 1)
 *   v j lb ub x0 [have]   variable bounds and starting values
 *   c i lb ub pi0 [have]  constraint bounds and dual starting values
 *   cc i j                constraint i complements variable j - 1 (cvar)
 *   o k sense constant    objective sense (0 min, 1 max), objconst(k)
 *   J i j a               linear Jacobian entries, sorted by (i, j)
 *   G k j a               linear objective entries, sorted by (k, j)
 * Without A_vals the goff fields of the Cgrad lists are checked: offsets
 * of a column-wise Jacobian, row-wise with ASL_rowwise_jac; a line
 * "goff i j got expected" reports each mismatch.
 * x0 and pi0 are "-" when the reader allocated no X0 / pi0; "have" (0/1)
 * is printed when havex0 / havepi0 were allocated.
 * reader: f, fg, fgh, pfgh, qp (qp_read, the solvers library).
 * Keys, set before the reader is called:
 *   xpi0=N     want_xpi0 (default 3)
 *   flags=N    added to the reader flags (decimal or 0x...), e.g.
 *              ASL_sep_U_arrays, ASL_rowwise_jac (affects only goff:
 *              A_vals stays column-wise), ASL_want_A_vals
 *   fortran=N  Fortran (offset of A_rownos and A_colstarts)
 *   avals=1    A_vals allocated by the caller (column-wise Jacobian)
 *   own=1      X0, pi0, LUv, LUrhs allocated by the caller
 *   jac=1      also call jacval at X0 (0.5 where there is no X0) and
 *              report "jacval i j got coefficient" for every entry of a
 *              linear row whose J[goff] is not its coefficient
 *   val=1      also print "f k value" for every objective and "b i value"
 *              for every constraint body at X0 (0.5 where there is no X0)
 *   nofile=1   return_nofile = 1: for a missing stub.nl jac0dim returns
 *              0 and nldump prints "jac0dim returns 0"
 *   part=bounds  print only "v j lb ub x0" (no "have"), "c i lb ub" and
 *              "o k sense", the format gen/gen_fixtures.py writes from
 *              AMPL (<fixture>.bounds)
 * Exit status 0; 2 for a usage error.  Compile with -DDERIVCHECK_ASL2
 * for solvers2.
 */
#include "asl.h"
#include <string.h>

static ASL *asl;
static int xpi0 = 3, xflags, fortran, avals, own, bounds_only, jac, val, nofile;

typedef struct Entry { int i, j, goff; real a; } Entry;

 static void
put(const char *s, real x)	/* a number, infinities as AMPL writes them */
{
	if (x >= Infinity)
		printf("%sInfinity", s);
	else if (x <= negInfinity)
		printf("%s-Infinity", s);
	else
		printf("%s%.17g", s, x);
}

 static int
reader_code(const char *r)
{
	if (!strcmp(r, "f"))
		return ASL_read_f;
	if (!strcmp(r, "fg") || !strcmp(r, "qp"))
		return ASL_read_fg;
	if (!strcmp(r, "fgh"))
		return ASL_read_fgh;
	if (!strcmp(r, "pfgh"))
		return ASL_read_pfgh;
	fprintf(stderr, "unknown reader %s\n", r);
	exit(2);
	return 0;
}

 static void
read_stub(FILE *nl, const char *r, int flags)
{
	if (!strcmp(r, "f"))
		f_read(nl, flags);
	else if (!strcmp(r, "fg"))
		fg_read(nl, flags);
	else if (!strcmp(r, "qp"))
		qp_read(nl, flags);
#ifndef DERIVCHECK_ASL2	/* solvers2 declares fgh_read without defining it */
	else if (!strcmp(r, "fgh"))
		fgh_read(nl, flags);
#endif
	else if (!strcmp(r, "pfgh"))
		pfgh_read(nl, flags);
	else {
		fprintf(stderr, "reader %s not in this library\n", r);
		exit(2);
		}
}

 static void
options(int argc, char **argv)
{
	int i;
	char *s, *v;

	for(i = 3; i < argc; i++) {
		s = argv[i];
		if (!(v = strchr(s, '='))) {
			fprintf(stderr, "bad argument %s\n", s);
			exit(2);
			}
		v++;
		if (!strncmp(s, "xpi0=", 5))
			xpi0 = atoi(v);
		else if (!strncmp(s, "flags=", 6))
			xflags = (int)strtol(v, 0, 0);
		else if (!strncmp(s, "fortran=", 8))
			fortran = atoi(v);
		else if (!strncmp(s, "avals=", 6))
			avals = atoi(v);
		else if (!strncmp(s, "own=", 4))
			own = atoi(v);
		else if (!strncmp(s, "nofile=", 7))
			nofile = atoi(v);
		else if (!strncmp(s, "val=", 4))
			val = atoi(v);
		else if (!strncmp(s, "jac=", 4))
			jac = atoi(v);
		else if (!strcmp(s, "part=bounds"))
			bounds_only = 1;
		else {
			fprintf(stderr, "bad argument %s\n", s);
			exit(2);
			}
		}
}

/* Fields a caller may set between jac0dim and the reader. */
 static void
preset(void)
{
	want_xpi0 = xpi0;
	Fortran = fortran;
	if (avals)
		A_vals = (real*)M1alloc(nzc*sizeof(real));
	if (own) {
		X0 = (real*)M1zapalloc(n_var*sizeof(real));
		pi0 = (real*)M1zapalloc((n_con + 1)*sizeof(real));
		LUv = (real*)M1alloc(2*n_var*sizeof(real));
		LUrhs = (real*)M1alloc(2*(n_con + 1)*sizeof(real));
		}
}

 static void
print_sizes(void)
{
	int i;

	printf("options");
	for(i = 0; i <= ampl_options[0]; i++)
		printf(" %d", ampl_options[i]);
	if (ampl_options[0] >= 2 && ampl_options[2] == 3)
		put(" vbtol ", ampl_vbtol);
	printf("\n");
	printf("sizes %d %d %d %d %d %d\n", n_var, n_con, n_obj, nranges, n_eqn,
		n_lcon);
	printf("sizes nl %d %d %d %d %d %d %d %d\n", nlc, nlo, nlvb, nlvc, nlvo,
		nlvbi, nlvci, nlvoi);
	printf("sizes int %d %d %d nz %d %d cc %d\n", nwv, nbv, niv, (int)nzc,
		nzo, n_cc);
}

 static void
lu(real *LU, real *U, int i, real *l, real *u)	/* either layout */
{
	if (U) {
		*l = LU[i];
		*u = U[i];
		}
	else {
		*l = LU[2*i];
		*u = LU[2*i + 1];
		}
}

 static void
print_vars(void)
{
	int j;
	real l, u;

	for(j = 0; j < n_var; j++) {
		lu(LUv, Uvx, j, &l, &u);
		printf("v %d", j);
		put(" ", l);
		put(" ", u);
		if (X0)
			put(" ", X0[j]);
		else
			printf(" %s", bounds_only ? "0" : "-");
		if (havex0 && !bounds_only)
			printf(" %d", havex0[j] != 0);
		printf("\n");
		}
}

 static void
print_cons(void)
{
	int i;
	real l, u;

	for(i = 0; i < n_con; i++) {
		lu(LUrhs, Urhsx, i, &l, &u);
		printf("c %d", i);
		put(" ", l);
		put(" ", u);
		if (!bounds_only) {
			if (pi0)
				put(" ", pi0[i]);
			else
				printf(" -");
			if (havepi0)
				printf(" %d", havepi0[i] != 0);
			}
		printf("\n");
		}
	if (cvar && !bounds_only)
		for(i = 0; i < n_con; i++)
			if (cvar[i])
				printf("cc %d %d\n", i, cvar[i]);
}

 static void
print_objs(void)
{
	int k;

	for(k = 0; k < n_obj; k++) {
		printf("o %d %d", k, objtype[k]);
		if (!bounds_only)
			put(" ", objconst(k));
		printf("\n");
		}
}

 static int
entcmp(const void *a, const void *b)
{
	const Entry *x = (const Entry*)a, *y = (const Entry*)b;

	return x->i != y->i ? x->i - y->i : x->j - y->j;
}

 static int
colstart(int i)
{
	return A_colstartsZ ? (int)A_colstartsZ[i] : A_colstarts[i];
}

/* Linear Jacobian entries from A_vals (column-wise whatever the flags)
 * or from the Cgrad lists. */
 static int
jacobian(Entry *e)
{
	cgrad *cg;
	int i, k, n = 0;

	if (A_vals) {	/* A_colstartsZ with ASL_use_Z */
		for(i = 0; i < n_var; i++)
			for(k = colstart(i) - Fortran;
			    k < colstart(i+1) - Fortran; k++, n++) {
				e[n].i = A_rownos[k] - Fortran;
				e[n].j = i;
				e[n].a = A_vals[k];
				}
		}
	else
		for(i = 0; i < n_con; i++)
			for(cg = Cgrad[i]; cg; cg = cg->next, n++) {
				e[n].i = i;
				e[n].j = cg->varno;
				e[n].goff = cg->goff;
				e[n].a = cg->coef;
				}
	return n;
}

 static int
colcmp(const void *a, const void *b)
{
	const Entry *x = (const Entry*)a, *y = (const Entry*)b;

	return x->j != y->j ? x->j - y->j : x->i - y->i;
}

/* After sorting by rows (ASL_rowwise_jac) or by columns, entry k must
 * have goff k; with ASL_J_zerodrop (pfgh) the dropped zeros keep their
 * places, so the offsets need only increase. */
 static void
check_goff(Entry *e, int n)
{
	int k;

	if (A_vals)
		return;
	qsort(e, n, sizeof(Entry),
		xflags & ASL_rowwise_jac ? entcmp : colcmp);
	for(k = 0; k < n; k++)
		if (xflags & ASL_J_zerodrop
		    ? e[k].goff >= nzc || (k && e[k].goff <= e[k-1].goff)
		    : e[k].goff != k)
			printf("goff %d %d %d %d\n", e[k].i, e[k].j, e[k].goff, k);
}

/* The starting point: X0, or 0.5 where the reader allocated none. */
 static real *
start_point(void)
{
	int i;
	real *x = (real*)Malloc(n_var*sizeof(real));

	for(i = 0; i < n_var; i++)
		x[i] = X0 ? X0[i] : 0.5;
	return x;
}

/* Objective values and constraint bodies at the starting point. */
 static void
print_values(void)
{
	int i;
	real *x = start_point();

	for(i = 0; i < n_obj; i++) {
		printf("f %d", i);
		put(" ", objval(i, x, 0));
		printf("\n");
		}
	for(i = 0; i < n_con; i++) {
		printf("b %d", i);
		put(" ", conival(i, x, 0));
		printf("\n");
		}
	free(x);
}

/* jacval writes the linear coefficients where goff says. */
 static void
check_jacval(void)
{
	cgrad *cg;
	fint ne = 0;
	int i;
	real *J, *x;

	x = start_point();
	J = (real*)Malloc(nzc*sizeof(real));
	jacval(x, J, &ne);
	for(i = nlc; i < n_con; i++)
		for(cg = Cgrad[i]; cg; cg = cg->next)
			if (J[cg->goff] != cg->coef) {
				printf("jacval %d %d", i, cg->varno);
				put(" ", J[cg->goff]);
				put(" ", cg->coef);
				printf("\n");
				}
	free(J);
	free(x);
}

 static void
print_entries(const char *what, Entry *e, int n)
{
	int k;

	qsort(e, n, sizeof(Entry), entcmp);
	for(k = 0; k < n; k++) {
		printf("%s %d %d", what, e[k].i, e[k].j);
		put(" ", e[k].a);
		printf("\n");
		}
}

 static void
print_linear(void)
{
	Entry *e;
	ograd *og;
	int k, n;

	n = nzc > nzo ? nzc : nzo;
	e = (Entry*)Malloc((n + 1)*sizeof(Entry));
	n = jacobian(e);
	check_goff(e, n);
	print_entries("J", e, n);
	for(n = k = 0; k < n_obj; k++)
		for(og = Ograd[k]; og; og = og->next, n++) {
			e[n].i = k;
			e[n].j = og->varno;
			e[n].a = og->coef;
			}
	print_entries("G", e, n);
	free(e);
}

 int
main(int argc, char **argv)
{
	FILE *nl;

	if (argc < 3) {
		fprintf(stderr, "usage: nldump stub reader [key=value ...]\n");
		return 2;
		}
	options(argc, argv);
	asl = ASL_alloc(reader_code(argv[2]));
	return_nofile = nofile;
	if (!(nl = jac0dim(argv[1], 0))) {
		printf("jac0dim returns 0\n");
		ASL_free(&asl);
		return 0;
		}
	preset();
	read_stub(nl, argv[2], ASL_allow_CLP | xflags);
	if (!bounds_only)
		print_sizes();
	print_vars();
	print_cons();
	print_objs();
	if (!bounds_only)
		print_linear();
	if (jac && !A_vals)
		check_jacval();
	if (val)
		print_values();
	ASL_free(&asl);
	return 0;
}

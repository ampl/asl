/* svccheck reader stub [options]
 *
 * The services a solver driver uses around the evaluation routines, run
 * in the order of a typical driver (Hooking Your Solver to AMPL,
 * sections 5-8):
 *   1. getstops: the solver options from $svccheck_options and from the
 *      command line, with the keyword functions of getstub.h;
 *   2. the .nl file read by the given reader (f, fg, fgh, pfgh, or "jac"
 *      for jac0dim alone) with the suffixes of table "suftab" declared,
 *      logical constraints allowed (ASL_allow_CLP);
 *   3. the names (var_name, con_name, lcon_name, obj_name) and the incoming
 *      suffix values;
 *   4. write_sol with a primal and dual point, output suffixes of every
 *      kind and a two-line message; then read_sol on the file written.
 * Everything is printed to stdout, one item per line, for a comparison
 * with a committed listing (cmpnum).  Parts 3 and 4 follow the formats of
 * gen/gen_fixtures.py, which writes the expected names and incoming
 * suffixes with AMPL.
 * Extra keywords (not of a driver): "keepall" reads with
 * ASL_keep_all_suffixes; "parts" selects what is printed and done (sum
 * of 1 options, 2 names, 4 incoming suffixes, 8 solution, 16 suf_sos with
 * the flags of keyword "sosflags", 32 mip_pri with $mip_priorities;
 * default 15);
 * "solve_result_num" is passed to write_sol; "readerr" reads with
 * ASL_return_read_err and prints the reader's return value.
 * Exit status: 0, or the status of the library's own exit (bad options).
 * Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include "getstub.h"
#include <string.h>

static ASL *asl;

/* Option values; their initial values are printed if no option sets them. */
static char *copt = "none";
static real dopt = -1.5;
static fint fopt = -2;
static int iopt = -3, k1opt, keepall, parts = 15, readerr, solve_result;
static int sosflags;
static Long lopt = -4;
static int ikopt;
static I_Known ik7 = { 7, &ikopt };
static real dkopt;
static D_Known dk = { 0.125, &dkopt };

/* Keywords that select what the test does are not echoed, so that the
 * listings do not depend on them. */
 static char *
quiet_I_val(Option_Info *oi, keyword *kw, char *v)
{
	oi->option_echo &= ~ASL_OI_echothis;
	return I_val(oi, kw, v);
}

 static char *
quiet_IK1_val(Option_Info *oi, keyword *kw, char *v)
{
	oi->option_echo &= ~ASL_OI_echothis;
	return IK1_val(oi, kw, v);
}

 static keyword
keywds[] = {	/* must be in alphabetical order */
	KW("cval",	C_val,	&copt,	"string value"),
	KW("dkn",	DK_val,	&dk,	"set dkn to 0.125"),
	KW("dval",	D_val,	&dopt,	"real value"),
	KW("fval",	FI_val,	&fopt,	"fint value"),
	KW("ikn",	IK_val,	&ik7,	"set ikn to 7"),
	KW("ival",	I_val,	&iopt,	"int value"),
	KW("k1",	IK1_val, &k1opt, "set k1 to 1"),
	KW("keepall",	quiet_IK1_val, &keepall, "keep all incoming suffixes"),
	KW("lval",	L_val,	&lopt,	"Long value"),
	KW("objno",	FI_val,	0,	"obj_no: objective index from 0"),
	KW("parts",	quiet_I_val, &parts,	"what to print: 1 2 4 8"),
	KW("readerr",	quiet_IK1_val, &readerr, "read with ASL_return_read_err"),
	KW("solve_result_num", I_val, &solve_result, "solve_result_num"),
	KW("sosflags",	quiet_I_val, &sosflags, "flags for suf_sos"),
	KW("wantsol",	WS_val,	0,	"solution report: 1 .sol, 2 x, 4 y, 8 no msg"),
	};

static char *usage[] = { "  svccheck reader stub [options]", 0 };

 static Option_Info
Oinfo = { "svccheck", "SVCCHECK", "svccheck_options", keywds, nkeywds, 0,
	"SVCCHECK test driver", usage, 0, 0, 0, 0, 20261204 };

/* Incoming suffixes as gen/gen_fixtures.py declares them in svc models,
 * and outgoing ones of every kind.  "ux" (in the models) is left out on
 * purpose: it reaches the program only with keepall. */
 static SufDecl
suftab[] = {
	{ "ic", 0, ASL_Sufkind_con },
	{ "io", 0, ASL_Sufkind_obj },
	{ "ip", 0, ASL_Sufkind_prob },
	{ "iv", 0, ASL_Sufkind_var },
	{ "priority", 0, ASL_Sufkind_var },
	{ "rcn", 0, ASL_Sufkind_con | ASL_Sufkind_real },
	{ "ref", 0, ASL_Sufkind_var | ASL_Sufkind_real },
	{ "rp", 0, ASL_Sufkind_prob | ASL_Sufkind_real },
	{ "rv", 0, ASL_Sufkind_var | ASL_Sufkind_real },
	{ "sos", 0, ASL_Sufkind_var },
	{ "sos", 0, ASL_Sufkind_con },
	{ "sosno", 0, ASL_Sufkind_var | ASL_Sufkind_real },
	{ "sosref", 0, ASL_Sufkind_var | ASL_Sufkind_real },
	{ "sstatus", 0, ASL_Sufkind_var, 1 },
	{ "sstatus", 0, ASL_Sufkind_con, 1 },
	{ "zcon", 0, ASL_Sufkind_con | ASL_Sufkind_real
		| ASL_Sufkind_output },
	{ "zobj", 0, ASL_Sufkind_obj | ASL_Sufkind_output },
	{ "zprob", 0, ASL_Sufkind_prob | ASL_Sufkind_real
		| ASL_Sufkind_output },
	{ "zvar", 0, ASL_Sufkind_var | ASL_Sufkind_real
		| ASL_Sufkind_output }
	};

 static void
print_options(void)
{
	printf("option cval %s\noption dkn %.17g\noption dval %.17g\n",
		copt, dkopt, dopt);
	printf("option fval %ld\noption ikn %d\noption ival %d\n",
		(long)fopt, ikopt, iopt);
	printf("option k1 %d\noption lval %ld\noption objno %ld\n",
		k1opt, (long)lopt, (long)obj_no);
	printf("option wantsol %d\n", Oinfo.wantsol);
}

 static int
reader_code(const char *reader)
{
	if (!strcmp(reader, "fgh"))
		return ASL_read_fgh;
	if (!strcmp(reader, "pfgh"))
		return ASL_read_pfgh;
	if (!strcmp(reader, "fg"))
		return ASL_read_fg;
	return ASL_read_f;
}

 static int
read_stub(FILE *nl, const char *reader, int flags)
{
	if (!strcmp(reader, "jac"))
		return fclose(nl);
	if (!strcmp(reader, "f"))
		return f_read(nl, flags);
	if (!strcmp(reader, "fg"))
		return fg_read(nl, flags);
#ifndef DERIVCHECK_ASL2	/* solvers2 declares fgh_read without defining it */
	if (!strcmp(reader, "fgh"))
		return fgh_read(nl, flags);
#endif
	if (!strcmp(reader, "pfgh"))
		return pfgh_read(nl, flags);
	else {
		fprintf(stderr, "unknown reader %s\n", reader);
		exit(2);
		}
	return 0;
}

 static void
print_names(void)
{
	int i;

	printf("sizes %d %d %d %d\n", n_var, n_con, n_obj, n_lcon);
	for(i = 0; i < n_var; i++)
		printf("v %d %s\n", i, var_name(i));
	for(i = 0; i < n_con; i++)
		printf("c %d %s\n", i, con_name(i));
	for(i = 0; i < n_lcon; i++)
		printf("l %d %s\n", i, lcon_name(i));
	for(i = 0; i < n_obj; i++)
		printf("o %d %s\n", i, obj_name(i));
}

 static int
sufcmp(const void *a, const void *b)
{
	return strcmp((*(SufDesc**)a)->sufname, (*(SufDesc**)b)->sufname);
}

/* The incoming values of one suffix: the nonzero entries. */
 static void
print_suffix(SufDesc *d)
{
	int i, k = d->kind & ASL_Sufkind_mask, n = (&asl->i.n_var_)[k];

	printf("S %d %s\n", k, d->sufname);
	if (k == ASL_Sufkind_prob)
		n = 1;
	for(i = 0; i < n; i++)
		if (d->kind & ASL_Sufkind_real) {
			if (d->u.r && d->u.r[i])
				printf("%d %.17g\n", i, d->u.r[i]);
			}
		else if (d->u.i && d->u.i[i])
			printf("%d %d\n", i, d->u.i[i]);
}

/* Suffixes with incoming values, by kind, sorted by name. */
 static void
print_suffixes(void)
{
	SufDesc *d, *v[64];
	int i, k, n;

	for(k = 0; k < 4; k++) {
		for(n = 0, d = asl->i.suffixes[k]; d && n < 64; d = d->next)
			if (d->kind & ASL_Sufkind_input)
				v[n++] = d;
		qsort(v, n, sizeof(SufDesc*), sufcmp);
		for(i = 0; i < n; i++)
			print_suffix(v[i]);
		}
}

/* Output suffixes: one value pattern per kind. */
 static void
put_suffixes(void)
{
	int i, *is, *ic, *io;
	real *rv, *rc;
	/* suf_rput keeps the pointer until write_sol: not on the stack */
	static real rp = 0.75;

	is = (int*)M1alloc((n_var + n_con + n_obj)*sizeof(int));
	ic = is + n_var;
	io = ic + n_con;
	rv = (real*)M1alloc((n_var + n_con)*sizeof(real));
	rc = rv + n_var;
	for(i = 0; i < n_var; i++) {
		is[i] = i % 4;	/* sstatus table: none bas sup low */
		rv[i] = i + 0.0625;
		}
	for(i = 0; i < n_con; i++) {
		ic[i] = (i + 1) % 4;
		rc[i] = -0.5 * i;
		}
	for(i = 0; i < n_obj; i++)
		io[i] = 10 + i;
	suf_iput("sstatus", ASL_Sufkind_var, is);
	suf_iput("sstatus", ASL_Sufkind_con, ic);
	suf_rput("zvar", ASL_Sufkind_var, rv);
	suf_rput("zcon", ASL_Sufkind_con, rc);
	suf_iput("zobj", ASL_Sufkind_obj, io);
	suf_rput("zprob", ASL_Sufkind_prob, &rp);
}

/* SOS sets as suf_sos returns them (Hooking, "Special ordered sets"),
 * with the problem sizes after the call: it removes the constraints and
 * variables AMPL added for piecewise-linear terms. */
 static void
sos(void)
{
	char *type;
	int copri[2] = { 7, 8 }, i, j, n, nnz, *pri, *beg, *ind;
	int nv = n_var, nc = n_con;
	real *ref;

	n = suf_sos(sosflags, &nnz, &type, &pri, copri, &beg, &ind, &ref);
	printf("suf_sos %d sets, %d members; sizes %d %d -> %d %d\n", n, nnz,
		nv, nc, n_var, n_con);
	for(i = 0; i < n; i++) {
		printf("set %d type %c priority %d:", i, type[i], pri[i]);
		for(j = beg[i]; j < beg[i+1]; j++)
			printf(" %s %.17g", var_name(ind[j]), ref[j]);
		printf("\n");
		}
}

/* Priorities from $mip_priorities ("name priority" pairs). */
 static void
priorities(void)
{
	int i, n, *start, *num, *pri;

	n = mip_pri(&start, &num, &pri, 1000);
	printf("mip_pri %d\n", n);
	for(i = 0; i < n; i++)
		printf("from %s count %d priority %d\n", var_name(start[i]),
			num[i], pri[i]);
}

 static void
print_point(const char *what, real *x, int n)
{
	int i;

	for(i = 0; i < n; i++)
		printf("%s %d %.17g\n", what, i, x[i]);
}

/* Writes x_j = j + 0.5, y_i = -(i + 1)/4 with the output suffixes, then
 * reads the .sol file back if one was written. */
 static void
solution(char *stub)
{
	real *x, *y, *x1 = 0, *y1 = 0;
	char *msg, solname[512];
	FILE *f;
	int i;

	x = (real*)M1alloc((n_var + n_con)*sizeof(real));
	y = x + n_var;
	for(i = 0; i < n_var; i++)
		x[i] = i + 0.5;
	for(i = 0; i < n_con; i++)
		y[i] = -(i + 1) / 4.;
	put_suffixes();
	solve_result_num = solve_result;
	write_sol("svccheck: first line\nsecond line", x, y, &Oinfo);
	fflush(stdout);
	snprintf(solname, sizeof(solname), "%s.sol", stub);
	if (!(f = fopen(solname, "rb")))
		return;
	fclose(f);
	msg = read_sol_ASL(asl, &x1, &y1);
	printf("read_sol message: %s\n", msg ? msg : "(null)");
	if (x1)
		print_point("x", x1, n_var);
	if (y1)
		print_point("y", y1, n_con);
}

 static void
bind_objno(void)	/* obj_no is a field of asl: known only now */
{
	int i;

	for(i = 0; i < nkeywds; i++)
		if (!strcmp(keywds[i].name, "objno"))
			keywds[i].info = (void*)&obj_no;
}

 int
main(int argc, char **argv)
{
	FILE *nl;
	char *stub, *reader;
	int flags, rv;

	if (argc < 3) {
		fprintf(stderr, "usage: svccheck reader stub [options]\n");
		return 2;
		}
	reader = argv[1];
	argv[1] = argv[0];
	asl = ASL_alloc(reader_code(reader));
	bind_objno();
	stub = getstops(argv + 1, &Oinfo);
	if (parts & 1)
		print_options();
	suf_declare(suftab, sizeof(suftab)/sizeof(SufDecl));
	nl = jac0dim(stub, 0);
	flags = ASL_allow_CLP | (keepall ? ASL_keep_all_suffixes : 0)
		| (readerr ? ASL_return_read_err : 0);
	rv = read_stub(nl, reader, flags);
	if (readerr) {
		printf("read returns %d\n", rv);
		if (rv)
			return 0;
		}
	if (parts & 2)
		print_names();
	if (parts & 4)
		print_suffixes();
	if (parts & 16)
		sos();
	if (parts & 32)
		priorities();
	if (parts & 8)
		solution(stub);
	ASL_free(&asl);
	return 0;
}

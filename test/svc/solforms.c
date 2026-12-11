/* solforms mode stub
 *
 * The forms of write_sol a driver uses besides the complete one of
 * svccheck.c, each followed by read_sol on the file written:
 *   jac    after jac0dim only (a driver that stops before reading the
 *          problem), no primal and no dual values
 *   none   after fg_read, no primal and no dual values
 *   x      primal values only
 *   y      dual values only
 *   nooi   primal and dual values, no Option_Info
 *   solf   write_solf_ASL with a file name of its own ("named.sol";
 *          read_sol reads "stub.sol", so this form is not read back)
 * amplflag is set, as by "-AMPL": the file is written for AMPL.
 * Prints what read_sol returned: the message, and the primal and dual
 * values or "absent".  The .sol file itself is compared too.
 */
#include <string.h>
#include "getstub.h"

static Option_Info Oinfo = { "solforms", "SOLFORMS", "solforms_options" };

 static void
show(const char *what, const real *v, int n)
{
	int i;

	if (!v) {
		printf("%s absent\n", what);
		return;
		}
	printf("%s %d", what, n);
	for (i = 0; i < n; i++)
		printf(" %.17g", v[i]);
	printf("\n");
}

 int
main(int argc, char **argv)
{
	ASL *asl;
	FILE *nl;
	char msg[64], *mode, *text;
	int i;
	real *x, *xr, *y, *yr;

	if (argc < 3) {
		fprintf(stderr, "usage: solforms mode stub\n");
		return 2;
		}
	mode = argv[1];
	asl = ASL_alloc(ASL_read_fg);
	nl = jac0dim(argv[2], (fint)strlen(argv[2]));
	if (strcmp(mode, "jac"))
		fg_read(nl, ASL_allow_CLP);	/* svc_suf has a logical constraint */
	else
		fclose(nl);
	amplflag = 1;
	x = (real*)Malloc((n_var + n_con + 2)*sizeof(real));
	y = x + n_var + 1;
	for (i = 0; i < n_var; i++)
		x[i] = 1. + .25*i;
	for (i = 0; i < n_con; i++)
		y[i] = -.125*(i + 1);
	sprintf(msg, "solforms %s\nsecond line", mode);
	if (!strcmp(mode, "solf")) {
		write_solf_ASL(asl, msg, x, y, &Oinfo, "named.sol");
		return 0;
		}
	if (!strcmp(mode, "nooi"))
		write_sol(msg, x, y, 0);
	else
		write_sol(msg, strcmp(mode, "x") ? 0 : x,
			strcmp(mode, "y") ? 0 : y, &Oinfo);
	text = read_sol_ASL(asl, &xr, &yr);
	printf("message: %s\n", text ? text : "(none)");
	show("x", xr, n_var);
	show("y", yr, n_con);
	return 0;
}

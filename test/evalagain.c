/* Evaluation errors at a repeated point (solvers and solvers2).
 *
 * usage: evalagain stub reader [mode]
 *   reader: fg | fgh | pfgh
 *   mode:   o = objval twice at the start point (default);
 *           c = conval twice;
 *           s = objval, sphsetup, objval (pfgh);
 *           k = xknowne, then objval.
 * The stub must have an evaluation error at the start point in a defined
 * variable shared by the objective and the constraints, which is computed
 * when x changes.  The first call must report the error, and so must the
 * second at the same point: it must not use the values that the failed
 * evaluation left.
 * Exit status: 0 = both errors reported, 4 = the second one was not,
 * 2 = usage error or no error at the first call.
 * Compile with -DEVALAGAIN_ASL2 for solvers2.
 */
#include "asl.h"
#include <string.h>

static ASL *asl;

static int reader_code(const char *r) {
	if (!strcmp(r, "fg"))   return ASL_read_fg;
	if (!strcmp(r, "fgh"))  return ASL_read_fgh;
	if (!strcmp(r, "pfgh")) return ASL_read_pfgh;
	fprintf(stderr, "unknown reader %s\n", r);
	exit(2);
	return 0;
}

int main(int argc, char **argv) {
	FILE *nl;
	fint ne;
	real *c, f;
	int rd;
	char mode;

	if (argc < 3) {
		fprintf(stderr, "usage: evalagain stub fg|fgh|pfgh [o|c|s|k]\n");
		return 2;
	}
	rd = reader_code(argv[2]);
	mode = argc > 3 ? argv[3][0] : 'o';
	if (!strchr("ocsk", mode) || (mode == 's' && rd != ASL_read_pfgh)) {
		fprintf(stderr, "mode %c: not one of o, c, s (pfgh), k\n", mode);
		return 2;
	}
	asl = ASL_alloc(rd);
	nl = jac0dim(argv[1], (fint)strlen(argv[1]));
	X0 = (real*)Malloc(n_var * sizeof(real));
	switch (rd) {
	  case ASL_read_fg:   fg_read(nl, 0);   break;
#ifndef EVALAGAIN_ASL2	/* solvers2 declares but does not define fgh_read */
	  case ASL_read_fgh:  fgh_read(nl, 0);  break;
#endif
	  case ASL_read_pfgh: pfgh_read(nl, 0); break;
	}
	if (!n_obj || !n_con) {
		fprintf(stderr, "the stub needs an objective and a constraint\n");
		return 2;
	}
	c = (real*)Malloc(n_con * sizeof(real));
	ne = 0;
	if (mode == 'k')
		xknowne(X0, &ne);
	else if (mode == 'c')
		conval(X0, c, &ne);
	else
		objval(0, X0, &ne);
	printf("first call: error %d\n", (int)ne);
	if (!ne)
		return 2;
	if (mode == 's')
		sphsetup(0, 1, 1, 1);
	ne = 0;
	if (mode == 'c') {
		conval(X0, c, &ne);
		f = c[0];
	}
	else
		f = objval(0, X0, &ne);
	printf("second call: error %d%s\n", (int)ne,
		ne ? "" : " (the values of the failed evaluation were used)");
	if (!ne)
		printf("  value %g\n", f);
	return ne ? 0 : 4;
}

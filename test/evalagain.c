/* Evaluation errors at a repeated point (solvers and solvers2).
 *
 * usage: evalagain stub reader [mode]
 *   reader: fg | fgh | pfgh
 *   mode:   o = objval twice at the start point (default);
 *           c = conval twice;
 *           g = objgrd twice;
 *           j = jacval twice;
 *           s = objval, sphsetup, objval (pfgh);
 *           k = xknowne, then objval;
 *           h = objval, then hvinit and hvcomp (fgh, pfgh);
 *           d = objval, then hvcompd (fgh, pfgh);
 *           z = objval, then hvcomps (fgh, pfgh);
 *           i = hvinite, then hvcomp (pfgh);
 *           e = objval, then sphese (pfgh);
 *           f = objval, then fullhese (pfgh).
 * The stub must have an evaluation error at the start point in a defined
 * variable shared by the objective and the constraints, which is computed
 * when x changes.  The first call must report the error, and so must the
 * second at the same point: it must not use the values that the failed
 * evaluation left.  The Hessian routines without nerror report it by a
 * jump to err_jmp.
 * Exit status: 0 = both errors reported, 4 = the second one was not,
 * 2 = usage error or no error at the first call.
 * Compile with -DEVALAGAIN_ASL2 for solvers2.
 */
#include "asl.h"
#include <string.h>

#ifdef EVALAGAIN_ASL2
#define HVINITE(y,ne) asl->p.Hvinite(asl->i.Ew0, ihd_limit, 0, 0, y, ne)
#else
#define HVINITE(y,ne) asl->p.Hvinite((ASL*)asl, ihd_limit, 0, 0, y, ne)
#endif

static ASL *asl;

static int reader_code(const char *r) {
	if (!strcmp(r, "fg"))   return ASL_read_fg;
	if (!strcmp(r, "fgh"))  return ASL_read_fgh;
	if (!strcmp(r, "pfgh")) return ASL_read_pfgh;
	fprintf(stderr, "unknown reader %s\n", r);
	exit(2);
	return 0;
}

/* Is the mode available for the reader? */
static int mode_ok(char mode, int rd) {
	if (!strchr("ocgjskhdzief", mode))
		return 0;
	if (strchr("hdz", mode))
		return rd != ASL_read_fg;
	if (strchr("sief", mode))
		return rd == ASL_read_pfgh;
	return 1;
}

/* The first call; returns its error flag. */
static fint first_call(char mode, real *c, real *g, real *y) {
	fint ne = 0;

	switch (mode) {
	  case 'k': xknowne(X0, &ne); break;
	  case 'c': conval(X0, c, &ne); break;
	  case 'g': objgrd(0, X0, g, &ne); break;
	  case 'j': jacval(X0, g, &ne); break;
	  case 'i': HVINITE(y, &ne); break;
	  default:  objval(0, X0, &ne);
	}
	return ne;
}

/* The Hessian routines of the second call (modes h, d, z, i, e, f), */
/* with the multipliers y and the direction p = (1, ..., 1). */
static fint hessian_call(char mode, real *y, real *w) {
	Jmp_buf jb;
	fint ne = 0;
	real *p = w + n_var * n_var;
	varno_t *z = (varno_t*)Malloc(n_var * sizeof(varno_t));
	int i;

	for (i = 0; i < n_var; ++i)
		p[i] = 1.;
	err_jmp = &jb;	/* an error without nerror jumps here */
	if (setjmp(jb.jb))
		ne = 1;
	else switch (mode) {
	  case 'd': hvcompd(w, p, -1); break;
	  case 'z': hvcomps(w, p, -1, n_var, z); break;
	  case 'e': sphese(w, 0, 0, y, &ne); break;
	  case 'f': fullhese(w, n_var, 0, 0, y, &ne); break;
	  default:	/* h, i */
		if (mode == 'h')
			hvinit(0, 0, y);
		hvcomp(w, p, 0, 0, y);
	}
	err_jmp = 0;
	free(z);
	return ne;
}

int main(int argc, char **argv) {
	FILE *nl;
	fint ne;
	real *c, f, *g, *w, *y;
	int i, rd;
	char mode;

	if (argc < 3) {
		fprintf(stderr, "usage: evalagain stub fg|fgh|pfgh [mode]\n");
		return 2;
	}
	rd = reader_code(argv[2]);
	mode = argc > 3 ? argv[3][0] : 'o';
	if (!mode_ok(mode, rd)) {
		fprintf(stderr, "mode %c: unknown or not for reader %s\n",
			mode, argv[2]);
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
	y = (real*)Malloc(n_con * sizeof(real));
	for (i = 0; i < n_con; ++i)
		y[i] = 1.;
	/* gradient, Jacobian, Hessian (dense for fullhes) and direction */
	i = n_var * (n_var + 1);
	if (i < nzc)
		i = nzc;
	g = w = (real*)Malloc(i * sizeof(real));
	ne = first_call(mode, c, g, y);
	printf("first call: error %d\n", (int)ne);
	if (!ne)
		return 2;
	if (mode == 's')
		sphsetup(0, 1, 1, 1);
	ne = 0;
	f = 0;
	switch (mode) {
	  case 'c': conval(X0, c, &ne); f = c[0]; break;
	  case 'g': objgrd(0, X0, g, &ne); f = g[0]; break;
	  case 'j': jacval(X0, g, &ne); f = g[0]; break;
	  case 'o': case 's': case 'k': f = objval(0, X0, &ne); break;
	  default:  ne = hessian_call(mode, y, w); f = w[0];
	}
	printf("second call: error %d%s\n", (int)ne,
		ne ? "" : " (the values of the failed evaluation were used)");
	if (!ne)
		printf("  value %g\n", f);
	return ne ? 0 : 4;
}

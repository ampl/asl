/* objrep stub reader ineq|eq|both R|N [sol|hes|hesobj]
 *
 * Objective replacement as drivers use it.  With ASL_obj_replace_ineq
 * or ASL_obj_replace_eq a reader replaces an objective c0 + c1*v, whose
 * variable v appears in one constraint only (c2*v + f(x) within bounds),
 * by the function of the other variables that the constraint gives it,
 * and removes the variable and the constraint.  The caller then sees a
 * problem with one variable and one constraint less.
 *
 * The reduced problem (read with the flags) is compared with the
 * original one (read without them, same reader):
 *   - the maps: vmap and cmap (null when nothing moved) list the
 *     original numbers of the variables and constraints kept, each
 *     once and in order, and get_vminv_ASL is the inverse of vmap;
 *     start values and bounds are those of the original entries;
 *   - at two points the replaced objective equals the original one
 *     when v is given the value that makes the removed constraint
 *     active; its gradient is that of -(c1/c2) f; the other objectives
 *     and the constraints, mapped, have the original values and
 *     gradients; every Jacobian entry (Cgrad with original variable
 *     numbers, goff) is the original one;
 *   - "hes" (pfgh): also the Hessian of the Lagrangian, which is the
 *     original one with the multiplier -(c1/c2) times the objective
 *     weight for the removed constraint;
 *   - "hesobj" (pfgh): the same Hessian, column by column with
 *     hvcompe, after objval of every objective alone at each point, as
 *     a solver that needs only the objective there calls it: the
 *     routine must evaluate the constraints itself.  It must report an
 *     error exactly when the original problem has one at the point,
 *     and agree with the original Hessian otherwise;
 *   - "sol": write_sol with vectors of the reduced sizes writes a
 *     solution of the original sizes, read back by read_sol on the
 *     original problem: the values kept at their original places, v
 *     computed from the removed constraint, and c1/c2 as the dual value
 *     of that constraint.  Run it in a scratch directory (it writes
 *     stub.sol).
 * "N" instead of "R": no replacement applies to this model; the
 * problem read with the flags must be the original one.
 * Tolerance 1e-9 (1 + |value|): two evaluations of the same expressions.
 * Exit status: 0 = agreement, 3 = a difference, 2 = usage error.
 * Compile with -DDERIVCHECK_ASL2 for solvers2.
 */
#include <string.h>
#include "getstub.h"

#ifdef DERIVCHECK_ASL2
#define HVCOMPE(h,v,ow,y,ne)	asl->p.Hvcompe(asl->i.Ew0,h,v,-1,ow,y,ne)
#else
#define HVCOMPE(h,v,ow,y,ne)	asl->p.Hvcompe(asl,h,v,-1,ow,y,ne)
#endif

static const char *stub, *reader;
static int nbad;

 static ASL *
open_problem(int flags)
{
	ASL *asl = ASL_alloc(strcmp(reader, "fg") ? strcmp(reader, "fgh")
		? ASL_read_pfgh : ASL_read_fgh : ASL_read_fg);
	FILE *nl = jac0dim((char*)stub, (fint)strlen(stub));

	X0 = (real*)Malloc((n_var + 1)*sizeof(real));
	pi0 = (real*)Malloc((n_con + 1)*sizeof(real));
	if (!strcmp(reader, "fg"))
		fg_read(nl, flags);
#ifndef DERIVCHECK_ASL2	/* solvers2 declares fgh_read without defining it */
	else if (!strcmp(reader, "fgh"))
		fgh_read(nl, flags);
#endif
	else if (!strcmp(reader, "pfgh"))
		pfgh_read(nl, flags);
	else {
		fprintf(stderr, "reader %s not available\n", reader);
		exit(2);
		}
	return asl;
}

 static void
differ(const char *what, int i, int j, real got, real expected)
{
	if (got == expected	/* also equal infinities */
	 || fabs(got - expected) <= 1e-9*(1. + fabs(expected)))
		return;
	nbad++;
	printf("MISMATCH %s[%d,%d]: %.17g, expected %.17g\n", what, i, j,
		got, expected);
}

 static void
bad(const char *what, int i, int got)
{
	nbad++;
	printf("MISMATCH %s[%d]: %d\n", what, i, got);
}

/* What was removed, found from the maps and the original problem. */
typedef struct Removed {
	int *vm, *cm;	/* original numbers of the entries kept */
	int v, c;	/* the variable and the constraint removed */
	int obj;	/* the objective replaced */
	real c1, c2;	/* its coefficient of v, and the constraint's */
	real rhs;	/* the bound at which the constraint is active */
} Removed;

/* A map of n entries into 0..n0-1: increasing, so each number at most
 * once; returns a copy (the identity for a null map) and the one number
 * missing in *gone (-1 if none). */
 static int *
checked_map(const char *what, const int *map, int n, int n0, int *gone)
{
	int i, *m = (int*)Malloc((n + 1)*sizeof(int)), next = 0;

	*gone = -1;
	for (i = 0; i < n; i++) {
		m[i] = map ? map[i] : i;
		if (m[i] < next || m[i] >= n0) {
			bad(what, i, m[i]);
			m[i] = next < n0 ? next : n0 - 1;
			}
		if (m[i] > next)
			*gone = next;
		next = m[i] + 1;
		}
	if (*gone < 0 && n < n0)
		*gone = n0 - 1;
	return m;
}

/* The objective that is c0 + c1*v alone, and the coefficient c2 of v in
 * the removed constraint.  The constraint is active at the bound the
 * objective pushes v against: minimizing c1*v moves the body c2*v + f
 * down if c1/c2 > 0, up otherwise; maximizing the reverse. */
 static void
find_objective(ASL *orig, Removed *R)
{
	ASL *asl = orig;
	cgrad *cg;
	int down, i;
	ograd *og;

	R->obj = -1;
	for (i = 0; i < n_obj; i++)
		if ((og = Ograd[i]) && !og->next && og->varno == R->v) {
			R->obj = i;
			R->c1 = og->coef;
			}
	R->c2 = 0.;
	for (cg = Cgrad[R->c]; cg; cg = cg->next)
		if (cg->varno == R->v)
			R->c2 = cg->coef;
	if (R->obj < 0 || R->c2 == 0.) {
		bad("no objective in the removed variable alone", R->v, R->c);
		R->obj = 0;
		R->c1 = R->c2 = 1.;
		}
	down = (R->c1/R->c2 > 0.) == (objtype[R->obj] == 0);
	R->rhs = LUrhs[2*R->c + !down];
}

/* Sizes, maps, start values and bounds of the reduced problem. */
 static void
check_maps(ASL *red, ASL *orig, Removed *R)
{
	ASL *asl = red;
	int i, n0 = orig->i.n_var_, m0 = orig->i.n_con_, *vmi;

	if (n_var != n0 - 1 || n_con != m0 - 1) {
		bad("sizes of the reduced problem", n_var, n_con);
		exit(3);
		}
	R->vm = checked_map("vmap", asl->i.vmap, n_var, n0, &R->v);
	R->cm = checked_map("cmap", asl->i.cmap, n_con, m0, &R->c);
	vmi = get_vminv_ASL(asl);
	for (i = 0; i < n_var; i++)
		if (vmi[R->vm[i]] != i)
			bad("get_vminv_ASL of vmap", i, vmi[R->vm[i]]);
	find_objective(orig, R);
	for (i = 0; i < n_var; i++) {
		differ("X0", i, 0, X0[i], orig->i.X0_[R->vm[i]]);
		differ("LUv", i, 0, LUv[2*i], orig->i.LUv_[2*R->vm[i]]);
		differ("LUv", i, 1, LUv[2*i+1], orig->i.LUv_[2*R->vm[i]+1]);
		}
	for (i = 0; i < n_con; i++) {
		differ("LUrhs", i, 0, LUrhs[2*i], orig->i.LUrhs_[2*R->cm[i]]);
		differ("LUrhs", i, 1, LUrhs[2*i+1],
			orig->i.LUrhs_[2*R->cm[i]+1]);
		}
}

/* The original point of a reduced one: v makes the removed constraint
 * active (its body is linear in v with coefficient c2). */
 static void
complete(ASL *orig, const Removed *R, const real *xr, int nr, real *x)
{
	ASL *asl = orig;
	fint ne = 0;
	int i;
	real body;

	for (i = 0; i < nr; i++)
		x[R->vm[i]] = xr[i];
	x[R->v] = 0.;
	body = conival(R->c, x, &ne);
	x[R->v] = (R->rhs - body)/R->c2;
	if (ne)
		bad("evaluation error in the removed constraint", R->c, ne);
}

/* Objectives and their gradients at xr (reduced) and x (original). */
 static void
compare_objectives(ASL *red, ASL *orig, const Removed *R, real *xr, real *x)
{
	fint ne = 0, ne0 = 0;
	int i, k, nr = red->i.n_var_, n0 = orig->i.n_var_;
	real f, f0, *G, *G0, *Gc;

	G = (real*)Malloc((nr + 2*n0 + 1)*sizeof(real));
	G0 = G + nr;
	Gc = G0 + n0;
	if (R->c >= 0)
		{ ASL *asl = orig; congrd(R->c, x, Gc, &ne0); }
	for (k = 0; k < red->i.n_obj_; k++) {
		{ ASL *asl = red; f = objval(k, xr, &ne);
		  objgrd(k, xr, G, &ne); }
		{ ASL *asl = orig; f0 = objval(k, x, &ne0);
		  objgrd(k, x, G0, &ne0); }
		differ("objval", k, 0, f, f0);
		for (i = 0; i < nr; i++)
			differ("objgrd", k, i, G[i], k != R->obj ? G0[R->vm[i]]
				: -R->c1/R->c2*Gc[R->vm[i]]);
		}
	if (ne || ne0)
		bad("evaluation error in an objective", (int)ne, (int)ne0);
	free(G);
}

/* The original Jacobian at x as a full matrix (row-major). */
 static real *
full_jacobian(ASL *asl, real *x)
{
	cgrad *cg;
	fint ne = 0;
	int i;
	real *D, *J;

	J = (real*)Malloc((nzc + 1)*sizeof(real));
	D = (real*)Malloc(((size_t)n_con*n_var + 1)*sizeof(real));
	memset(D, 0, (size_t)n_con*n_var*sizeof(real));
	jacval(x, J, &ne);
	if (ne)
		bad("evaluation error in the original Jacobian", 0, (int)ne);
	for (i = 0; i < n_con; i++)
		for (cg = Cgrad[i]; cg; cg = cg->next)
			D[(size_t)i*n_var + cg->varno] = J[cg->goff];
	free(J);
	return D;
}

/* Number of entries of the original row i, without the removed
 * variable. */
 static int
row_entries(ASL *asl, int i, int without)
{
	cgrad *cg;
	int n = 0;

	for (cg = Cgrad[i]; cg; cg = cg->next)
		n += cg->varno != without;
	return n;
}

/* Constraint bodies and the Jacobian: Cgrad of the reduced problem
 * keeps the original variable numbers; goff numbers its entries. */
 static void
compare_constraints(ASL *red, ASL *orig, const Removed *R, real *xr, real *x)
{
	ASL *asl = red;
	cgrad *cg;
	fint ne = 0, ne0 = 0;
	int i, n, n0 = orig->i.n_var_, nz = 0, *vmi = get_vminv_ASL(red);
	real *c, *c0, *D = full_jacobian(orig, x), *J;

	c = (real*)Malloc((n_con + orig->i.n_con_ + nzc + 2)*sizeof(real));
	c0 = c + n_con;
	J = c0 + orig->i.n_con_;
	conval(xr, c, &ne);
	jacval(xr, J, &ne);
	{ ASL *asl = orig; conval(x, c0, &ne0); }
	for (i = 0; i < n_con; i++) {
		differ("conval", i, 0, c[i], c0[R->cm[i]]);
		for (n = 0, cg = Cgrad[i]; cg; cg = cg->next, n++) {
			if (cg->varno < 0 || cg->varno >= n0
			 || cg->varno == R->v || cg->goff < 0 || cg->goff >= nzc
			 || vmi[cg->varno] < 0 || vmi[cg->varno] >= n_var) {
				bad("Cgrad entry", i, cg->varno);
				continue;
				}
			differ("jacval", i, cg->varno, J[cg->goff],
				D[(size_t)R->cm[i]*n0 + cg->varno]);
			}
		if (n != row_entries(orig, R->cm[i], R->v))
			bad("number of Cgrad entries in row", i, n);
		nz += n;
		}
	if (nz != nzc)
		bad("nzc", nzc, nz);
	if (ne || ne0)
		bad("evaluation error in the constraints", (int)ne, (int)ne0);
	free(c);
	free(D);
}

/* Weights for the Hessians of the Lagrangian: objectives 1, 2, ..,
 * multipliers 0.5, 1, .. for the reduced problem's constraints (y) and
 * the original ones they are (y0); the removed constraint enters the
 * original one with the weight of the replaced objective times
 * -(c1/c2).  Returns ow, followed by y and y0. */
 static real *
hessian_weights(ASL *red, ASL *orig, const Removed *R)
{
	int i, mr = red->i.n_con_, m0 = orig->i.n_con_, no = orig->i.n_obj_;
	real *ow, *y, *y0;

	ow = (real*)Malloc((no + mr + m0 + 1)*sizeof(real));
	y = ow + no;
	y0 = y + mr;
	for (i = 0; i < no; i++)
		ow[i] = i + 1;
	y0[R->c] = -R->c1/R->c2*ow[R->obj];
	for (i = 0; i < mr; i++)
		y0[R->cm[i]] = y[i] = 0.5*(i + 1);
	return ow;
}

/* The original Hessian of the Lagrangian (fullhes, which writes the
 * nonlinear variables' block; the other entries are zeros). */
 static real *
original_hessian(ASL *asl, real *ow, real *y0)
{
	real *H0 = (real*)Malloc(((size_t)n_var*n_var + !n_var)*sizeof(real));

	memset(H0, 0, (size_t)n_var*n_var*sizeof(real));
	fullhes(H0, n_var, -1, ow, y0);
	return H0;
}

/* The Hessian of the Lagrangian (weights of hessian_weights) with
 * fullhes in both problems. */
 static void
compare_hessians(ASL *red, ASL *orig, const Removed *R)
{
	int i, j, nr = red->i.n_var_, n0 = orig->i.n_var_;
	real *H, *H0, *ow, *y, *y0;

	/* Separate blocks of exactly n*n entries, so that a fullhes that
	 * writes past its matrix is seen (by AddressSanitizer) and does
	 * not land in the other matrix or in the weights. */
	H = (real*)Malloc(((size_t)nr*nr + !nr)*sizeof(real));
	memset(H, 0, (size_t)nr*nr*sizeof(real));
	ow = hessian_weights(red, orig, R);
	y = ow + orig->i.n_obj_;
	y0 = y + red->i.n_con_;
	{ ASL *asl = red; fullhes(H, nr, -1, ow, y); }
	H0 = original_hessian(orig, ow, y0);
	for (i = 0; i < nr; i++)
		for (j = 0; j < nr; j++)
			differ("fullhes", i, j, H[(size_t)i*nr + j],
				H0[(size_t)R->vm[i]*n0 + R->vm[j]]);
	free(ow);
	free(H0);
	free(H);
}

/* "hesobj": the reduced problem's Hessian of the Lagrangian column by
 * column with hvcompe (not fullhes, which has a defect of its own with
 * objective replacement).  It must report an error exactly when err0
 * (the original problem has one at the point), and equal the original
 * Hessian otherwise. */
 static void
compare_hessian_columns(ASL *red, ASL *orig, const Removed *R, int err0)
{
	fint ne = 0;
	int i, j, nr = red->i.n_var_, n0 = orig->i.n_var_;
	real *H, *H0, *ow, *v, *y, *y0;

	H = (real*)Malloc(((size_t)nr*nr + nr + 1)*sizeof(real));
	v = H + (size_t)nr*nr;
	ow = hessian_weights(red, orig, R);
	y = ow + orig->i.n_obj_;
	y0 = y + red->i.n_con_;
	for (j = 0; j < nr && !ne; j++) {
		ASL *asl = red;
		for (i = 0; i < nr; i++)
			v[i] = i == j;
		HVCOMPE(H + (size_t)j*nr, v, ow, y, &ne);
		}
	if ((ne != 0) != err0)
		bad(err0 ? "hvcompe: no error, the original problem has one"
			: "hvcompe: an error", 0, (int)ne);
	else if (!err0) {
		H0 = original_hessian(orig, ow, y0);
		for (j = 0; j < nr; j++)
			for (i = 0; i < nr; i++)
				differ("hvcompe", i, j, H[(size_t)j*nr + i],
					H0[(size_t)R->vm[i]*n0 + R->vm[j]]);
		free(H0);
		}
	free(ow);
	free(H);
}

 static void
compare_at(ASL *red, ASL *orig, const Removed *R, real *xr, int hes)
{
	real *x = (real*)Malloc((orig->i.n_var_ + 1)*sizeof(real));

	complete(orig, R, xr, red->i.n_var_, x);
	compare_objectives(red, orig, R, xr, x);
	compare_constraints(red, orig, R, xr, x);
	if (hes)
		compare_hessians(red, orig, R);
	free(x);
}

/* "hesobj": objval of every objective alone at xr in the reduced
 * problem; all functions of the original problem at x, whose errors
 * the reduced problem's Hessian routine must report. */
 static void
hessian_after_objval(ASL *red, ASL *orig, const Removed *R, real *xr)
{
	fint ne = 0, ne0 = 0;
	int k;
	real *x = (real*)Malloc((orig->i.n_var_ + orig->i.n_con_ + 1)
		*sizeof(real)), *c0 = x + orig->i.n_var_;

	complete(orig, R, xr, red->i.n_var_, x);
	for (k = 0; k < red->i.n_obj_; k++)
		{ ASL *asl = red; ne = 0; objval(k, xr, &ne); }
	{ ASL *asl = orig;
	  for (k = 0; k < n_obj; k++)
		objval(k, x, &ne0);
	  if (n_con)
		conval(x, c0, &ne0); }
	compare_hessian_columns(red, orig, R, ne0 != 0);
	free(x);
}

/* write_sol from the reduced problem, read_sol on the original one. */
 static void
compare_solution(ASL *red, ASL *orig, const Removed *R, real *xr)
{
	char *msg;
	int i, nr = red->i.n_var_, mr = red->i.n_con_;
	real *x, *x0 = 0, *y, *y0 = 0;

	y = (real*)Malloc((mr + orig->i.n_var_ + 1)*sizeof(real));
	x = y + mr;
	for (i = 0; i < mr; i++)
		y[i] = 0.25*(i + 1);
	complete(orig, R, xr, nr, x);
	red->i.amplflag_ = 1;	/* as "-AMPL": the file is for AMPL */
	{ ASL *asl = red; write_sol("reduced problem", xr, y, 0); }
	msg = read_sol_ASL(orig, &x0, &y0);
	if (!msg || !x0 || !y0) {
		bad("read_sol", 0, 0);
		return;
		}
	for (i = 0; i < orig->i.n_var_; i++)
		differ("solution x", i, 0, x0[i], x[i]);
	for (i = 0; i < mr; i++)
		differ("solution y", R->cm[i], 0, y0[R->cm[i]], y[i]);
	differ("solution y, removed constraint", R->c, 0, y0[R->c],
		R->c1/R->c2);
}

 static void
second_point(ASL *asl, const real *x, real *x1)
{
	int i;
	real d;

	for (i = 0; i < n_var; i++) {
		d = 0.05*(1. + fabs(x[i]));
		x1[i] = x[i] + d <= LUv[2*i+1] ? x[i] + d : x[i] - d;
		}
}

 static void
replaced(ASL *red, ASL *orig, int sol, int hes)
{
	Removed R;
	real *x1;

	check_maps(red, orig, &R);
	x1 = (real*)Malloc((red->i.n_var_ + 1)*sizeof(real));
	second_point(red, red->i.X0_, x1);
	if (sol) {
		compare_solution(red, orig, &R, x1);
		return;
		}
	if (hes == 2) {	/* the start point, x1, the start point again */
		hessian_after_objval(red, orig, &R, red->i.X0_);
		hessian_after_objval(red, orig, &R, x1);
		hessian_after_objval(red, orig, &R, red->i.X0_);
		return;
		}
	compare_at(red, orig, &R, red->i.X0_, hes);
	compare_at(red, orig, &R, x1, hes);
	compare_at(red, orig, &R, red->i.X0_, hes);
}

/* No replacement: the same problem, with identity maps. */
 static void
unchanged(ASL *red, ASL *orig)
{
	Removed R;
	ASL *asl = red;
	int gone;

	if (n_var != orig->i.n_var_ || n_con != orig->i.n_con_) {
		bad("sizes changed", n_var, n_con);
		return;
		}
	R.vm = checked_map("vmap", asl->i.vmap, n_var, n_var, &gone);
	R.cm = checked_map("cmap", asl->i.cmap, n_con, n_con, &gone);
	R.v = R.c = R.obj = -1;
	R.c1 = R.c2 = 1.;
	compare_objectives(red, orig, &R, X0, orig->i.X0_);
	compare_constraints(red, orig, &R, X0, orig->i.X0_);
}

 int
main(int argc, char **argv)
{
	ASL *orig, *red;
	int flags, hes, sol;

	sol = argc > 5 && !strcmp(argv[5], "sol");
	hes = argc <= 5 || strcmp(argv[2], "pfgh") ? 0
		: !strcmp(argv[5], "hes") ? 1 : !strcmp(argv[5], "hesobj") ? 2 : 0;
	if (argc < 5 || (argc > 5 && !sol && !hes)) {
		fprintf(stderr, "usage: objrep stub reader ineq|eq|both R|N "
			"[sol|hes|hesobj]\n");
		return 2;
		}
	stub = argv[1];
	reader = argv[2];
	flags = !strcmp(argv[3], "ineq") ? ASL_obj_replace_ineq
		: !strcmp(argv[3], "eq") ? ASL_obj_replace_eq
		: ASL_obj_replace_ineq | ASL_obj_replace_eq;
	orig = open_problem(0);
	red = open_problem(flags);
	if (argv[4][0] == 'R')
		replaced(red, orig, sol, hes);
	else
		unchanged(red, orig);
	printf("objrep %s %s: %d mismatches\n", argv[3], argv[4], nbad);
	return nbad ? 3 : 0;
}

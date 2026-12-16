/* The imported functions of the tests (feat/func fixtures), registered
 * by the funcadd() below, which the readers call: no shared library is
 * loaded.  (A solver links funcadd1.c from the library instead, which
 * loads the libraries named by AMPLFUNC or "-i".)  Included by one
 * source file of each program that reads those fixtures (funccheck.c,
 * ../fixedcompare.c).
 *   xexpy(a, b) = a*exp(b)
 *   quad3(a, b, c) = a*b + b*c^2
 *   sel(name, a) = a^2 for name "sq", a^3 for "cube": a string argument
 *   fval(a) = a^2, an error for a < 0
 *   fder(a) = a^2, no first derivative at a = 0
 *   fhes(a) = a^2, no second derivative at a = 0
 * Each returns its first and second partial derivatives when asked.
 * calls[] counts the calls of each function.
 */
#include <math.h>
#include <string.h>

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

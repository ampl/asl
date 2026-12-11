/* cmpnum expected got [atol [rtol]]
 *
 * Compares two text files line by line and token by token (tokens are
 * separated by blanks, tabs and commas; a carriage return at the end of
 * a line is ignored).  Two tokens agree when they are the same text, or
 * when both are numbers a and b with |a - b| <= atol + rtol*max(|a|,|b|)
 * (both finite; an infinity agrees only with the same infinity, a NaN
 * only with the same text).
 * With atol = rtol = 0 (the default) the files must be the same text.
 * Exit status 0: no difference; 1: differences (the first few are
 * printed); 2: a file cannot be read.
 */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { LineMax = 65536, ShowMax = 10 };

static const char Seps[] = " \t,\r\n";

 static int
is_number(const char *tok, size_t len, double *v)
{
	char buf[128], *end;

	if (len == 0 || len >= sizeof(buf))
		return 0;
	memcpy(buf, tok, len);
	buf[len] = 0;
	*v = strtod(buf, &end);
	return end != buf && *end == 0;
}

 static int
tokens_agree(const char *a, size_t la, const char *b, size_t lb,
	double atol, double rtol)
{
	double va, vb, scale;

	if (la == lb && !memcmp(a, b, la))
		return 1;
	if (atol <= 0. && rtol <= 0.)
		return 0;
	if (!is_number(a, la, &va) || !is_number(b, lb, &vb))
		return 0;
	if (va == vb)
		return 1;
	/* Unequal: an infinity or a NaN on either side is a difference
	 * (rtol*scale would be infinite). */
	if (!(fabs(va) <= DBL_MAX && fabs(vb) <= DBL_MAX))
		return 0;
	scale = fabs(va) > fabs(vb) ? fabs(va) : fabs(vb);
	return fabs(va - vb) <= atol + rtol*scale;
}

/* With tolerances zero, lines must be equal apart from the line end. */
 static int
lines_agree(const char *a, const char *b, double atol, double rtol)
{
	size_t la, lb;

	if (atol <= 0. && rtol <= 0.) {
		la = strcspn(a, "\r\n");
		lb = strcspn(b, "\r\n");
		return la == lb && !memcmp(a, b, la);
		}
	for(;;) {
		a += strspn(a, Seps);
		b += strspn(b, Seps);
		la = strcspn(a, Seps);
		lb = strcspn(b, Seps);
		if (!la || !lb)
			return la == lb;
		if (!tokens_agree(a, la, b, lb, atol, rtol))
			return 0;
		a += la;
		b += lb;
		}
}

 static void
show(long line, const char *what, const char *s)
{
	printf("line %ld %s: %.*s\n", line, what, (int)strcspn(s, "\r\n"), s);
}

 int
main(int argc, char **argv)
{
	FILE *fe, *fg;
	char *be, *bg, *le, *lg;
	double atol, rtol;
	long line, ndiff;

	if (argc < 3) {
		fprintf(stderr, "usage: %s expected got [atol [rtol]]\n", argv[0]);
		return 2;
		}
	atol = argc > 3 ? atof(argv[3]) : 0.;
	rtol = argc > 4 ? atof(argv[4]) : 0.;
	fe = fopen(argv[1], "rb");
	fg = fopen(argv[2], "rb");
	if (!fe || !fg) {
		fprintf(stderr, "cannot open %s\n", fe ? argv[2] : argv[1]);
		return 2;
		}
	be = (char*)malloc(LineMax);
	bg = (char*)malloc(LineMax);
	for(line = 1, ndiff = 0;; line++) {
		le = fgets(be, LineMax, fe);
		lg = fgets(bg, LineMax, fg);
		if (!le && !lg)
			break;
		if (le && lg && lines_agree(le, lg, atol, rtol))
			continue;
		if (++ndiff <= ShowMax) {
			show(line, "expected", le ? le : "<end of file>");
			show(line, "got     ", lg ? lg : "<end of file>");
			}
		}
	printf("%ld differing line%s\n", ndiff, ndiff == 1 ? "" : "s");
	return ndiff != 0;
}

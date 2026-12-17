/* numcheck [special | objprec n]
 *
 * The library's conversions between numbers and text against the C
 * library, which is taken as correct (correctly rounded, C99):
 *   g_fmt (shortest round-trip text): reads back to the same number, with
 *     no more significant digits than the shortest "%.*e" that does;
 *   g_fmtp(x, p), p = 1..17: the value of "%.*e" with p digits;
 *   strtod (strtod_ASL): the same double and end as the C library's;
 *   Sprintf, Snprintf (printf.c): the same text as snprintf, except
 *     where printf.c documents its own behaviour: "%.0g" is the shortest
 *     text that reads back to the number (checked like g_fmt);
 *     the text of -0, infinities and NaN is listed by "special";
 *   g_fmt_decpt, g_fmt_E: a decimal point / "E" where documented.
 * On hard values (boundaries, halfway cases, powers of ten) and on 20000
 * doubles with pseudo-random bit patterns (fixed seed).
 * "special" prints the text of infinities and NaN for a comparison with a
 * committed file.  "objprec n": g_fmtop equals g_fmtp(., n) (run with
 * $objective_precision = n).
 * Exit status: 0 = agreement, 3 = a difference (printed).
 */
#include "asl.h"
#include <string.h>
#include <float.h>

/* The C library's routines, not the library's replacements. */
#undef strtod
#undef snprintf
#undef sprintf
#undef printf
#undef fprintf

static int nbad, nkind;
static char kinds[64][40];
static int kindcount[64];
static unsigned long long seed = 0x9e3779b97f4a7c15ULL;

 static double
next_double(void)	/* xorshift64*: a finite double from random bits */
{
	double x;
	unsigned long long u;

	do {
		seed ^= seed >> 12;
		seed ^= seed << 25;
		seed ^= seed >> 27;
		u = seed * 2685821657736338717ULL;
		memcpy(&x, &u, sizeof(x));
		} while(x != x || x - x != 0.);
	return x;
}

 static int
first_of_kind(const char *what)	/* 1 for the first 3 cases of a kind */
{
	int i;

	for(i = 0; i < nkind; i++)
		if (!strcmp(kinds[i], what))
			return ++kindcount[i] <= 3;
	if (nkind < 64) {
		snprintf(kinds[nkind], sizeof(kinds[0]), "%s", what);
		kindcount[nkind++] = 1;
		}
	return 1;
}

 static void
bad(const char *what, double x, const char *got, const char *want)
{
	++nbad;
	if (first_of_kind(what))
		printf("MISMATCH %s %.17g: got \"%s\", expected \"%s\"\n",
			what, x, got, want);
}

/* Significant digits of a numeral: digits before any exponent, without
 * leading zeros and trailing zeros of the mantissa. */
 static int
sig_digits(const char *s)
{
	int n = 0, z = 0, started = 0;

	for(; *s && *s != 'e' && *s != 'E'; s++) {
		if (*s < '0' || *s > '9')
			continue;
		if (*s == '0' && !started)
			continue;
		started = 1;
		if (*s == '0')
			z++;
		else {
			n += z + 1;
			z = 0;
			}
		}
	return n ? n : 1;
}

 static int
shortest(double x)	/* fewest "%.*e" digits that read back to x */
{
	char buf[64];
	int p;

	for(p = 1; p < 17; p++) {
		snprintf(buf, sizeof(buf), "%.*e", p - 1, x);
		if (strtod(buf, 0) == x)
			break;
		}
	return p;
}

 static void
check_g_fmt(double x)
{
	char buf[64], want[64];

	g_fmt(buf, x);
	snprintf(want, sizeof(want), "%.17g", x);
	if (strtod(buf, 0) != x)
		bad("g_fmt read back", x, buf, want);
	else if (x && sig_digits(buf) > shortest(x))
		bad("g_fmt not shortest", x, buf, want);
}

 static void
check_g_fmtp(double x)
{
	char buf[64], want[64];
	int p;

	for(p = 1; p <= 17; p++) {
		g_fmtp(buf, x, p);
		snprintf(want, sizeof(want), "%.*e", p - 1, x);
		if (strtod(buf, 0) != strtod(want, 0))
			bad("g_fmtp", x, buf, want);
		}
}

static const char *formats[] = { "%.17g", "%g", "%.3e", "%.0e", "%.2f",
	"%.0f", "%12.5g", "%-10.3g|", "%+.4e", "%#.0f", 0 };

 static void
check_printf(double x)
{
	char got[512], want[512], what[32];
	int i;

	if (!x)
		return;	/* -0: see special() */
	Sprintf(got, "%.0g", x);
	snprintf(want, sizeof(want), "%.17g", x);
	if (strtod(got, 0) != x || sig_digits(got) > shortest(x))
		bad("Sprintf %.0g shortest", x, got, want);
	for(i = 0; formats[i]; i++) {
		if (fabs(x) > 1e40 && strchr(formats[i], 'f'))
			continue;	/* long, and checked enough by %e */
		snprintf(want, sizeof(want), formats[i], x);
		Sprintf(got, formats[i], x);
		snprintf(what, sizeof(what), "Sprintf %s", formats[i]);
		if (strcmp(got, want))
			bad(what, x, got, want);
		Snprintf(got, 8, formats[i], x);
		want[7] = 0;
		snprintf(what, sizeof(what), "Snprintf(8) %s", formats[i]);
		if (strcmp(got, want))
			bad(what, x, got, want);
		}
}

static const char *numerals[] = {
	"0", "-0", "1", "0.1", "0.3", "1e23", "8.98846567431158e307",
	"1.7976931348623157e308", "1.7976931348623158e308",
	"2.2250738585072011e-308", "2.2250738585072014e-308",
	"4.9406564584124654e-324", "2.4703282292062327e-324",
	"2.4703282292062328e-324", "9007199254740993", "9007199254740995",
	"123456789012345678901234567890", "1.00000000000000011102230246251565",
	"0.000000000000000000000000000000000000001", "1e-400", "1e400",
	"-1e400", ".5", "5.", "1e", "1e+", "+.e1", "0x10", "  7", "3.0e-0x",
	"4.35", "0.1e-1", "100000000000000000000000", 0 };

 static void
check_strtod(const char *s)
{
	char *e1, *e2, got[64], want[64];
	double a, b;

	a = strtod_ASL(s, &e1);
	b = strtod(s, &e2);
	if (memcmp(&a, &b, sizeof(a)) || e1 - s != e2 - s) {
		snprintf(got, sizeof(got), "%.17g end %d", a, (int)(e1 - s));
		snprintf(want, sizeof(want), "%.17g end %d", b, (int)(e2 - s));
		if (++nbad <= 40)
			printf("MISMATCH strtod \"%s\": got %s, expected %s\n",
				s, got, want);
		}
}

static double hard[] = { 0., 1., -1., 0.1, 1./3., 2./3., 5e-324,
	2.2250738585072014e-308, 2.2250738585072009e-308, DBL_MAX, -DBL_MAX,
	1e21, 1e22, 1e23, 9007199254740992., 9007199254740994., 0.5, 1.5,
	2.5, 1e15, 1e16, 1e17, 123456.5, 0.000123456, 1e-5, 1e-4, 999999.5,
	9.5, 0.95, 0.05, 1e-7, 4.35, 1e100, 3.0517578125e-05 };

 static void
check_value(double x)
{
	check_g_fmt(x);
	check_g_fmt(-x);
	check_g_fmtp(x);
	check_printf(x);
	check_printf(-x);
}

 static void
check_variants(void)	/* g_fmt_decpt and g_fmt_E */
{
	char buf[64];
	static double v[] = { 0., 3., 1e20, 2.5e-30, 123. };
	int i;

	for(i = 0; i < 5; i++) {
		g_fmt_decpt = 1;
		g_fmt(buf, v[i]);
		if (!strchr(buf, '.') || strtod(buf, 0) != v[i])
			bad("g_fmt_decpt = 1", v[i], buf, "with '.'");
		g_fmt_decpt = 0;
		g_fmt_E = 'E';
		g_fmt(buf, v[i]);
		if (strchr(buf, 'e') || strtod(buf, 0) != v[i])
			bad("g_fmt_E = 'E'", v[i], buf, "with 'E' or none");
		g_fmt_E = 'e';
		}
}

 static int
special(void)
{
	char buf[64];
	static double z;	/* volatile enough: static, not const */
	double v[3];
	int i;

	v[0] = 1. / z;
	v[1] = -v[0];
	/* Inf - Inf is a NaN whose sign depends on the processor (x86-64:
	 * sign bit set, which g_fmt prints as -NaN); fabs clears it. */
	v[2] = fabs(v[0] - v[0]);
	for(i = 0; i < 3; i++) {
		g_fmt(buf, v[i]);
		printf("g_fmt %s\n", buf);
		Sprintf(buf, "%g", v[i]);
		printf("Sprintf %%g %s\n", buf);
		Sprintf(buf, "%.3e", v[i]);
		printf("Sprintf %%.3e %s\n", buf);
		}
	z = -z;		/* -0 */
	g_fmt(buf, z);
	printf("g_fmt -0 %s\n", buf);
	for(i = 0; i < 3; i++) {
		Sprintf(buf, i == 0 ? "%g" : i == 1 ? "%.2f" : "%.1e", z);
		printf("Sprintf -0 %s\n", buf);
		}
	return 0;
}

 static int
objprec(int n)
{
	char got[64], want[64];
	int i;

	for(i = 0; i < 34; i++) {
		g_fmtop(got, hard[i]);
		g_fmtp(want, hard[i], n);
		if (strcmp(got, want))
			bad("g_fmtop", hard[i], got, want);
		}
	return nbad ? 3 : 0;
}

 int
main(int argc, char **argv)
{
	int i;

	if (argc > 1 && !strcmp(argv[1], "special"))
		return special();
	if (argc > 2 && !strcmp(argv[1], "objprec"))
		return objprec(atoi(argv[2]));
	for(i = 0; i < (int)(sizeof(hard)/sizeof(double)); i++)
		check_value(hard[i]);
	for(i = 0; i < 20000; i++)
		check_value(next_double());
	for(i = 0; numerals[i]; i++)
		check_strtod(numerals[i]);
	check_variants();
	for(i = 0; i < nkind; i++)
		printf("%d mismatches of kind %s\n", kindcount[i], kinds[i]);
	return nbad ? 3 : 0;
}

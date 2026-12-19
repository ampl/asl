/* Contributed by Sergei Bochkanov, 2026. */
/* Compare a masked model with an AMPL reduction or with the unmasked
 * model at a regular point. These small fixtures have at most 12 rows
 * and 12 columns. The Jacobian below is expanded by constraint.
 *   fixedcompare stub fg|pfgh [mode]
 * mode: replace (ASL_obj_replace_ineq), rowwise (ASL_rowwise_jac), cc
 * (ASL_cc_simplify, row-wise), ihd0 (ihd_limit 0), threads (hesvecth 4,
 * sph_opts 512, asl2-mt), threads_hvinit (also sph_opts 256), or the AMPL
 * reduction.
 * pfgh also compares duthes, sphes, and hvcomp, hvcompd and hvcomps
 * with every unit direction, those along fixed variables included.
 * Entries a routine leaves alone keep their value (Guard): beyond the
 * n by n block of fullhes and duthes (n = max(c_vars, o_vars)), outside
 * the sparse structures, and after the n_var entries of a product. */
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "asl_pfgh.h"

#define CHECK(e) do { if (!(e)) { \
	fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #e); \
	return 1; } } while(0)

enum { N = 12 };
typedef struct {
	real f, c[N], g[N], j[N][N], h[N][N];
	real d[N][N], s[N][N], hv[N][N], pd[N+1][N][N], ps[N+1][N][N];
	} Result;

static const char *variant = "";
static const real Guard = 12345.678;

static void guard(real *a, size_t n)
{
	while(n--)
		*a++ = Guard;
	}

static int guarded(const real *a, size_t n)
{
	while(n--)
		if (*a++ != Guard)
			return 0;
	return 1;
	}

static ASL *load(const char *stub, int reader, int flags)
{
	ASL *asl = ASL_alloc(reader);
	FILE *nl = jac0dim(stub, strlen(stub));
	int err;

	want_xpi0 = 1;
	flags |= ASL_return_read_err;
	err = reader == ASL_read_fg ? fg_read(nl, flags) : pfgh_read(nl, flags);
	if (err || !X0 || n_var > N || n_con > N || nzc > N*N) {
		ASL_free(&asl);
		return 0;
		}
	return asl;
	}

/* pfgh: duthes, sphes, and the products with each unit direction, after
 * an hvinit, so that both evaluations call hvcomp with the same history. */
static int second(ASL *asl, Result *out, real *y)
{
	SputInfo *spi;
	real e[N], t[N*N];
	varno_t k, rv, z[N];
	int co, i, j;
	fint err = 0;

	guard(&out->d[0][0], N*N);
	guard(&out->s[0][0], N*N);
	guard(&out->hv[0][0], N*N);
	guard(&out->pd[0][0][0], (N+1)*N*N);
	guard(&out->ps[0][0][0], (N+1)*N*N);
	guard(t, N*N);
	duthese(t, 0, 0, y, &err);
	CHECK(!err);
	for(j = 0; j < n_var; ++j)
		for(i = 0; i <= j; ++i)
			out->d[i][j] = t[j*(j+1)/2 + i];
	CHECK(sphsetup(0, 0, n_con > 0, 1) >= 0);
	spi = asl->i.Ew0->Sputinfo;
	guard(t, N*N);
	sphese(t, 0, 0, y, &err);
	CHECK(!err);
	for(j = 0; j < n_var; ++j)
		for(k = spi->hcolstarts[j]; k < spi->hcolstarts[j+1]; ++k) {
			CHECK(spi->hrownos[k] >= 0 && spi->hrownos[k] <= j);
			out->s[spi->hrownos[k]][j] = t[k];
			}
	hvinit(0, 0, y);
	for(j = 0; j < n_var; ++j) {
		memset(e, 0, sizeof(e));
		e[j] = 1.;
		guard(t, 2*N);
		hvcomp(t, e, 0, 0, y);
		CHECK(guarded(t + n_var, 2*N - n_var));
		for(i = 0; i < n_var; ++i)
			out->hv[i][j] = t[i];
		/* Objective replacement maps hvcomp (obj_adj.c), but not
		 * hvcompd and hvcomps: they keep the internal numbering. */
		for(co = n_obj ? -1 : 0; co < n_con && !asl->i.Or; ++co) {
			guard(t, 2*N);
			hvcompd(t, e, co);
			CHECK(guarded(t + n_var, 2*N - n_var));
			for(i = 0; i < n_var; ++i)
				out->pd[co+1][i][j] = t[i];
			guard(t, 2*N);
			rv = hvcomps(t, e, co, n_var, z);
			CHECK(rv >= 0 && rv <= n_var && guarded(t + n_var, 2*N - n_var));
			for(k = 0; k < rv; ++k) {
				CHECK(z[k] >= 0 && z[k] < n_var);
				out->ps[co+1][z[k]][j] = t[k];
				}
			}
		}
	return 0;
	}

static int evaluate(ASL *asl, Result *out)
{
	real jac[N*N], y[N], row[N*N];
	cgrad *cg;
	int i, j, k, mode, *vmi = 0;
	fint err = 0;

	memset(out, 0, sizeof(*out));
	out->f = objval(0, X0, &err);
	CHECK(!err);
	conval(X0, out->c, &err);
	CHECK(!err);
	objgrd(0, X0, out->g, &err);
	CHECK(!err);
	jacval(X0, jac, &err);
	CHECK(!err);
	if (asl->i.vmap)
		vmi = get_vminv_ASL(asl);
	for(i = 0; i < n_con; ++i) {
		y[i] = i + 1.;
		for(mode = 0; mode < 3; ++mode) {
			asl->i.congrd_mode = mode;
			congrd(i, X0, row, &err);
			CHECK(!err);
			k = 0;
			for(cg = Cgrad[i]; cg; cg = cg->next, ++k) {
				j = vmi ? vmi[cg->varno] : cg->varno;
				CHECK(j >= 0 && j < n_var);
				out->j[i][j] = jac[cg->goff];
				CHECK(row[mode == 0 ? j : mode == 1 ? k : cg->goff] == out->j[i][j]);
				}
			}
		}
	asl->i.congrd_mode = 0;
	if (asl->i.ASLtype == ASL_read_pfgh) {
		guard(&out->h[0][0], N*N);
		fullhese(&out->h[0][0], N, 0, 0, y, &err);
		CHECK(!err && !second(asl, out, y));
		}
	return 0;
	}

static int same(real a, real b, int reduced)
{
	if (reduced)
		return fabs(a-b) <= 1e-11*(1. + fabs(b));
	return isfinite(a) && !memcmp(&a, &b, sizeof(real));
	}

/* An entry the routine writes (in): a free one agrees bit for bit, a
 * fixed one is +0 when requested.  One it leaves alone keeps Guard. */
static int entry(real a, real b, int in, int isfree, int flags)
{
	if (!in || isfree)
		return same(a, b, 0);
	return !flags || same(a, 0., 0);
	}

/* In the AMPL reference only the first variable has disappeared. */
static int compare(ASL *asl, const Result *ref, const unsigned char *fixed,
	int flags, int shift)
{
	Result r;
	int co, i, j, n = c_vars >= o_vars ? c_vars : o_vars, pfgh, isfree;

	pfgh = asl->i.ASLtype == ASL_read_pfgh;
	setfixedmask(fixed, flags);
	CHECK(!evaluate(asl, &r));
	CHECK(same(r.f, ref->f, shift));
	for(i = 0; i < n_con; ++i)
		CHECK(same(r.c[i], ref->c[i], shift));
	for(i = 0; i < n_var; ++i) {
		if (!fixed[i])
			CHECK(same(r.g[i], ref->g[i-shift], shift));
		else if (flags)
			CHECK(same(r.g[i], 0., 0));
		for(j = 0; j < n_con; ++j)
			if (!fixed[i])
				CHECK(same(r.j[j][i], ref->j[j][i-shift], shift));
			else if (flags)
				CHECK(same(r.j[j][i], 0., 0));
		for(j = 0; j < n_var; ++j)
			if (pfgh && (i >= n || j >= n))
				CHECK(same(r.h[i][j], Guard, 0));
			else if (!fixed[i] && !fixed[j])
				CHECK(same(r.h[i][j], ref->h[i-shift][j-shift], shift));
			else if (flags)
				CHECK(same(r.h[i][j], 0., 0));
		}
	if (!pfgh || shift)
		return 0;
	/* Row i, column or direction j. */
	for(i = 0; i < n_var; ++i)
		for(j = 0; j < n_var; ++j) {
			isfree = !fixed[i] && !fixed[j];
			if (i <= j)
				CHECK(entry(r.d[i][j], ref->d[i][j], j < n, isfree, flags));
			CHECK(entry(r.s[i][j], ref->s[i][j],
				ref->s[i][j] != Guard, isfree, flags));
			CHECK(entry(r.hv[i][j], ref->hv[i][j], 1, isfree, flags));
			for(co = n_obj ? 0 : 1; co <= n_con && !asl->i.Or; ++co) {
				CHECK(entry(r.pd[co][i][j], ref->pd[co][i][j],
					1, isfree, flags));
				CHECK(entry(r.ps[co][i][j], ref->ps[co][i][j],
					ref->ps[co][i][j] != Guard, isfree, flags));
				}
			}
	return 0;
	}

static int run(const char *stub, const char *reference, int reader, int flags)
{
	ASL *asl;
	Result ref;
	unsigned char fixed[N] = {1};
	unsigned int state = 1234567;
	int i, k;
	fint err = 0;

	if (reference) {
		asl = load(reference, reader, 0);
		CHECK(asl && n_var == 2 && !evaluate(asl, &ref));
		ASL_free(&asl);
		asl = load(stub, reader, 0);
		CHECK(asl && n_var == 3 && X0[0] == 0.);
		CHECK(!compare(asl, &ref, fixed, 0, 1));
		CHECK(!compare(asl, &ref, fixed, ASL_fixed_zero, 1));
		setfixedmask(NULL, 0);
		objgrd(0, X0, ref.g, &err);
		CHECK(err || !isfinite(ref.g[0]));
		}
	else {
		asl = load(stub, reader, flags);
		CHECK(asl);
		if (!strcmp(variant, "ihd0"))
			ihd_limit = 0;
		else if (!strncmp(variant, "threads", 7)) {
			((ASL_pfgh*)asl)->P.hesvecth = 4;
			/* threads also for products of little work */
			((ASL_pfgh*)asl)->P.sph_opts |= 512;
			if (variant[7])	/* threads_hvinit */
				((ASL_pfgh*)asl)->P.sph_opts |= 256;
			}
		if (flags & ASL_obj_replace_ineq)
			CHECK(asl->i.Or && asl->i.vmap);
		else {
			varscale(0, 2., &err);
			CHECK(!err);
			}
		CHECK(!evaluate(asl, &ref));
		for(k = 0; k < 18; ++k) {
			for(i = 0; i < n_var; ++i) {
				state = state * 1664525u + 1013904223u;
				fixed[i] = k < 2 ? k : (state >> 31) & 1;
				}
			CHECK(!compare(asl, &ref, fixed, 0, 0));
			CHECK(!compare(asl, &ref, fixed, ASL_fixed_zero, 0));
			}
		}
	ASL_free(&asl);
	return 0;
	}

int main(int argc, char **argv)
{
	int flags = 0;
	const char *reference = 0;
	CHECK(argc == 3 || argc == 4);
	if (argc == 4) {
		variant = argv[3];
		if (!strcmp(argv[3], "replace"))
			flags = ASL_obj_replace_ineq;
		else if (!strcmp(argv[3], "rowwise"))
			flags = ASL_rowwise_jac;
		else if (!strcmp(argv[3], "cc"))
			flags = ASL_cc_simplify | ASL_rowwise_jac;
		else if (strcmp(argv[3], "ihd0") && strncmp(argv[3], "threads", 7))
			reference = argv[3];
		}
	CHECK(!run(argv[1], reference,
		strcmp(argv[2], "fg") ? ASL_read_pfgh : ASL_read_fg, flags));
	return 0;
	}

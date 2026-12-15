/* Compare a masked model with an AMPL reduction or with the unmasked
 * model at a regular point. These small fixtures have at most 8 rows
 * and 8 columns. The Jacobian below is expanded by constraint. */
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "asl.h"

#define CHECK(e) do { if (!(e)) { \
	fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #e); \
	return 1; } } while(0)

enum { N = 8 };
typedef struct {
	real f, c[N], g[N], j[N][N], h[N][N];
	} Result;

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
		fullhese(&out->h[0][0], N, 0, 0, y, &err);
		CHECK(!err);
		}
	return 0;
	}

static int same(real a, real b, int reduced)
{
	if (reduced)
		return fabs(a-b) <= 1e-11*(1. + fabs(b));
	return isfinite(a) && !memcmp(&a, &b, sizeof(real));
	}

/* In the AMPL reference only the first variable has disappeared. */
static int compare(ASL *asl, const Result *ref, const unsigned char *fixed,
	int flags, int shift)
{
	Result r;
	int i, j;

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
			if (!fixed[i] && !fixed[j])
				CHECK(same(r.h[i][j], ref->h[i-shift][j-shift], shift));
			else if (flags)
				CHECK(same(r.h[i][j], 0., 0));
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
	CHECK(argc == 2 || argc == 3);
	if (argc == 3) {
		if (!strcmp(argv[2], "replace"))
			flags = ASL_obj_replace_ineq;
		else if (!strcmp(argv[2], "rowwise"))
			flags = ASL_rowwise_jac;
		else
			reference = argv[2];
		}
	CHECK(!run(argv[1], reference, ASL_read_fg, flags));
	CHECK(!run(argv[1], reference, ASL_read_pfgh, flags));
	return 0;
	}

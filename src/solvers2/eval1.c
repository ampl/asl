/*******************************************************************
Copyright (C) 2017, 2018, 2019, 2020 AMPL Optimization, Inc.; written by David M. Gay.

Permission to use, copy, modify, and distribute this software and its
documentation for any purpose and without fee is hereby granted,
provided that the above copyright notice appear in all copies and that
both that the copyright notice and this permission notice and warranty
disclaimer appear in supporting documentation.

The author and AMPL Optimization, Inc. disclaim all warranties with
regard to this software, including all implied warranties of
merchantability and fitness.  In no event shall the author be liable
for any special, indirect or consequential damages or any damages
whatsoever resulting from loss of use, data or profits, whether in an
action of contract, negligence or other tortious action, arising out
of or in connection with the use or performance of this software.
*******************************************************************/

#include "nlp.h"
#include "fixedmask.h"
#include "opno.hd"
#include "errchk.h"

#ifdef No_dtoa

 static real
Round(real x, int prec)
{
	real scale;
	int flip;

	if (!x)
		return x;
	flip = 0;
	if (x < 0.) {
		x = -x;
		flip = 1;
		}
	if (!prec)
		x = floor(x + 0.5);
	else if (prec > 0) {
		scale = mypow(10., (real)prec);
		x = floor(x*scale + 0.5) / scale;
		}
	else {
		scale = mypow(10., -(real)prec);
		x = scale*floor(x/scale + 0.5);
		}
	return flip ? -x : x;
	}
#else

 static real
Round(real x, int prec)
{
	char *b, *s, sbuf[400], *se;
	int decpt, L, sign;
	char buf[96];

	if (!x)
		return x;
	s = dtoa_r(x, 3, prec, &decpt, &sign, &se, sbuf, sizeof(sbuf));
	if (decpt == 9999) {
 zreturn:
		return x;
		}
	L = se - s;
	if (L <= 0) {
		x = 0.;
		goto zreturn;
		}
	if (L > 80)
		se = s + 80;
	b = buf;
	if (sign)
	*b++ = '-';
	*b++ = '.';
	while(s < se)
		*b++ = *s++;
	*b = 0;
	if (decpt)
		snprintf(b, buf + sizeof(buf) - b, "e%d", decpt);
	return strtod(buf, (char **)0);
	}
#endif

 typedef struct
jb_st {
	jmp_buf jb;
	} jb_st;

 static int
rcompj(const void *a, const void *b, void *v)
{
	jb_st *J;
	real t = *(real *)a - *(real *)b;

	if (!t) {
		J = (jb_st*)v;
		longjmp(J->jb, 1);
		}
	return t < 0 ? -1 : 1;
	}

#define introuble(who, a, jv) introuble_ASL(ew, who, a, jv)
#define introuble2(who, a, b, jv) introuble2_ASL(ew, who, a, b, jv)
#define zero_div(L,s) zero_div_ASL(ew, L, s)

/* With want_deriv = 0, eval1 skips the partial derivatives of pow
 * and signpow other than a square, the elementary functions other
 * than exp, and imported functions (those that compute them under
 * Partials); the other operations store theirs anyway (squares, also
 * signpow(x,2), exp, whose partial is its value, saturated tanh,
 * which stores 0) or need none (sums, products).
 * Partials says whether to compute them and, when it says no,
 * records in x0kind that some were skipped (ASL_partials_skipped).  The
 * value routines clear that bit before an evaluation and test it after:
 * an evaluation that skipped nothing left in w what one with partials
 * would, so the derivative routines may reuse it (see derivs_again). */
#define Partials (wd || skipped_partials(ew))

 static int
skipped_partials(EvalWorkspace *ew)
{
	ew->x0kind |= ASL_partials_skipped;
	return 0;
	}


 static real
eval1(int *o, EvalWorkspace *ew)
{
	TMInfo T, *T1, *T1prev;
	U rv, tv;
	arglist *al;
	char buf[32], *s;
	const char **sa;
	derpblock **db, **db1;
	func_info *fi;
	int i, j, k, n, *o1, **pop, prec, sign, wd, wdf, z;
	jb_st J;
	plterm *p;
	real L, R, *bs, rbuf[128], *rp, t, t0, t1, *w;
	static real Le10;

	w = ew->w;
	wd = ew->wantderiv;
	rv.d = 0.;

 top:
	switch(*o) {
	  case nOPRET:
		rv.d = w[o[1]];
		goto done;
	  case nOPPLUS:
		w[o[1]] = w[o[2]] + w[o[3]];
		o += 4;
		goto top;
	  case nOPMINUS:
		w[o[1]] = w[o[2]] - w[o[3]];
		o += 4;
		goto top;
	  case nOPMULT:
		w[o[1]] = w[o[2]] * w[o[3]];
		o += 4;
		goto top;
	  case nOPDIV0:
		L = w[o[2]];
		if (!(R = w[o[3]])
#ifdef WANT_INFNAN
		 && !L
#endif
			)
			zero_div(L, "/");
		w[o[1]] = L / R;
		o += 4;
		goto top;
	  case nOPDIV1:
		L = w[o[2]];
		if (!(R = w[o[3]])
#ifdef WANT_INFNAN
		 && !L
#endif
			)
			zero_div(L, "/");
		w[i = o[1]] = L / R;
		w[i+1] = 1. / R;
		o += 4;
		goto top;
	  case nOPDIV2:
		L = w[o[2]];
		if (!(R = w[o[3]])
#ifdef WANT_INFNAN
		 && !L
#endif
			)
			zero_div(L, "/");
		w[i = o[1]] = rv.d = L / R;
		w[i+1] = -rv.d / R;
		o += 4;
		goto top;
	  case nOPDIV3:
		L = w[o[2]];
		if (!(R = w[o[3]])
#ifdef WANT_INFNAN
		 && !L
#endif
			)
			zero_div(L, "/");
		w[i = o[1]] = rv.d = L / R;
		w[i+2] = -rv.d * (w[i+1] = 1. / R);
		o += 4;
		goto top;
	  case nOPREM0:
		L = w[o[2]];
		R = w[o[3]];
		rv.d = fmod(L,R);
		if (errchk(rv))
			introuble2("fmod",L,R,1);
		w[o[1]] = rv.d;
		o += 4;
		goto top;
	  case nOPREM1:
		L = w[o[2]];
		R = w[o[3]];
		rv.d = fmod(L,R);
		if (errchk(rv))
			introuble2("fmod",L,R,1);
		w[i = o[1]] = rv.d;
		t = -L / R;
		w[i+1] = t >= 0. ? floor(t) : ceil(t);
		o += 4;
		goto top;
	  case nOPPOW0:
		rv.d = w[i = o[1]] = mypow(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv)) {
#ifdef WANT_INFNAN
			if (!L && R < 0.) {
				errno_set(0);
				return w[i] = Infinity;
				}
#endif
			introuble2("pow",L,R,1);
			}
		o += 4;
		goto top;
	  case nOPPOW1:
		rv.d = w[i = o[1]] = mypow(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv)) {
#ifdef WANT_INFNAN
			if (!L && R < 0.) {
				errno_set(0);
				if (Partials)
					w[i] = w[i+1] = w[i+2] = Infinity;
				return w[i] = Infinity;
				}
#endif
			introuble2("pow",L,R,1);
			}
		if (Partials) {
			if (L > 0. || (L < 0. && fixed_exponent_ASL(ew, o[3], R)))
				w[i+1] = R * (rv.d/L);
			else if (L != 0.) {
	 bad:
				introuble2("pow'",L,R,2);
				}
			else {
				if (R > 1. || (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2])))
					w[i+1] = 0.;
				else if (R == 1.) {
					w[i+1] = 1.;
					}
				else
#ifdef WANT_INFNAN
					w[i+1] = Infinity;
#else
					goto bad;
#endif
				}
			}
		o += 4;
		goto top;
	  case nOPPOW2:
		rv.d = w[i = o[1]] = mypow(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv)) {
#ifdef WANT_INFNAN
			if (!L && R < 0.) {
				errno_set(0);
				if (Partials)
					w[i] = w[i+1] = Infinity;
				return w[i] = Infinity;
				}
#endif
			goto bad;
			}
		if (Partials) {
			if (L > 0.)
				w[i+1] = log(L) * rv.d;
			else if (L < 0. && fixed_exponent_ASL(ew, o[3], R))
				w[i+1] = 0.;
			else if (L != 0.)
				goto bad;
			else {
				if (R > 1. || (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2])))
					w[i+1] = 0.;
				else if (R == 1.)
					w[i+1] = 0.;
				else
#ifdef WANT_INFNAN
					w[i+1] = negInfinity;
#else
					goto bad;
#endif
				}
			}
		o += 4;
		goto top;
	  case nOPPOW3:
		rv.d = w[i = o[1]] = mypow(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv)) {
#ifdef WANT_INFNAN
			if (!L && R < 0.) {
				errno_set(0);
				if (Partials)
					w[i] = w[i+1] = w[i+2] = Infinity;
				return w[i] = Infinity;
				}
#endif
			introuble2("pow",L,R,1);
			}
		if (Partials) {
			if (L > 0.) {
				w[i+1] = R * (rv.d/L);
				w[i+2] = log(L) * rv.d;
				}
			else if (L < 0. && fixed_exponent_ASL(ew, o[3], R)) {
				w[i+1] = R * (rv.d/L);
				w[i+2] = 0.;
				}
			else if (L != 0.)
				goto bad;
			else {
				if (R > 1. || (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2])))
					w[i+1] = w[i+2] = 0.;
				else if (R == 1.) {
					w[i+1] = 1.;
					w[i+2] = 0.;
					}
				else
#ifdef WANT_INFNAN
					{
					w[i+1] = Infinity;
					w[i+2] = negInfinity;
					}
#else
					goto bad;
#endif
				}
			}
		o += 4;
		goto top;
	  case nOPPOW4:
		rv.d = w[i = o[1]] = mypow(L = w[o[2]], R = w[o[3]]);
		/* R = constant integer */
		if (errchk(rv)) {
#ifdef WANT_INFNAN
			if (!L && R < 0.) {
				errno_set(0);
				if (Partials)
					w[i] = w[i+1] = w[i+2] = Infinity;
				return w[i] = Infinity;
				}
#endif
			introuble2("pow",L,R,1);
			}
		if (Partials) {
			if (L != 0.)
				w[i+1] = R * (rv.d/L);
			else {
				if (R > 1.)
					w[i+1] = 0.;
				else if (R == 1.) {
					w[i+1] = 1.;
					}
				else
#ifdef WANT_INFNAN
					w[i+1] = Infinity;
#else
					goto bad;
#endif
				}
			}
		o += 4;
		goto top;
	  case nOPLESS0:
		rv.d = w[o[2]] - w[o[3]];
		if (rv.d < 0.)
			rv.d = 0.;
		w[o[1]] = rv.d;
		o += 4;
		goto top;
	  Opalign(OPLESSalign)
	  case nOPLESS1:
		i = o[1];
		db = (derpblock**)(o + 4);
		db1 = (derpblock**)&w[i+1];
		if ((rv.d = w[o[2]] - w[o[3]]) >= 0.)
			*db1 = db[0];
		else {
			rv.d = 0.;
			*db1 = db[1];
			}
		w[i] = rv.d;
		o = (int*)&db[2];
		goto top;
	  case nOPMINLIST0:
		i = 3;
		rv.d = w[o[3]];
		k = i + o[2];
		while(++i < k) {
			t = w[o[i]];
			if (rv.d > t)
				rv.d = t;
			}
		w[o[1]] = rv.d;
		o += k;
		goto top;
	  Opalign(OPMINLIST1align)
	  case nOPMINLIST1:
		n = o[2];
		o1 = o + 3;
		rv.d = w[*o1];
		i = j = 0;
		while(++i < n) {
			t = w[o1[i]];
			if (rv.d > t) {
				rv.d = t;
				j = i;
				}
			}
		w[i = o[1]] = rv.d;
		o1 += n;
		*(derpblock**)&w[i+1] = ((derpblock**)o1)[j];
		o = (int*)&((derpblock**)o1)[n];
		goto top;
	  case nOPMAXLIST0:
		i = 3;
		rv.d = w[o[3]];
		k = i + o[2];
		while(++i < k) {
			t = w[o[i]];
			if (rv.d < t)
				rv.d = t;
			}
		w[o[1]] = rv.d;
		o += k;
		goto top;
	  Opalign(OPMAXLIST1align)
	  case nOPMAXLIST1:
		n = o[2];
		o1 = o + 3;
		rv.d = w[*o1];
		i = j = 0;
		while(++i < n) {
			t = w[o1[i]];
			if (rv.d < t) {
				rv.d = t;
				j = i;
				}
			}
		w[i = o[1]] = rv.d;
		o1 += n;
		*(derpblock**)&w[i+1] = ((derpblock**)o1)[j];
		o = (int*)&((derpblock**)o1)[n];
		goto top;
	  case nFLOOR:
		w[o[1]] = floor(w[o[2]]);
		o += 3;
		goto top;
	  case nCEIL:
		w[o[1]] = ceil(w[o[2]]);
		o += 3;
		goto top;
	  case nOPABS0:
		if ((rv.d = w[o[2]]) < 0.)
			rv.d = -rv.d;
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOPABS1:
		t = 1.;
		if ((rv.d = w[o[2]]) < 0.) {
			rv.d = -rv.d;
			t = -1.;
			}
		w[i = o[1]] = rv.d;
		w[i+1] = t;
		o += 3;
		goto top;
	  case nOPUMINUS:
		w[o[1]] = -w[o[2]];
		o += 3;
		goto top;
	  Opalign(OPORalign)
	  case nOPOR:
		pop = (int**)&o[3];
		if (w[o[2]] != 0.) {
			w[o[1]] = 1.;
			o = *pop;
			goto top;
			}
		o = (int*)&pop[1];
		goto top;
	  Opalign(OPANDalign)
	  case nOPAND:
		pop = (int**)&o[3];
		if (w[o[2]] == 0.) {
			w[o[1]] = 0.;
			o = *pop;
			goto top;
			}
		o = (int*)&pop[1];
		goto top;
	  case nOPLT:
	  case nOPNOTATMOST:
		w[o[1]] = w[o[2]] < w[o[3]] ? 1. : 0.;
		o += 4;
		goto top;
	  case nOPLE:
	  case nOPATLEAST:
		w[o[1]] = w[o[2]] <= w[o[3]] ? 1. : 0.;
		o += 4;
		goto top;
	  case nOPEQ:
	  case nOPEXACTLY:
		w[o[1]] = w[o[2]] == w[o[3]] ? 1. : 0.;
		o += 4;
		goto top;
	  case nOPGE:
	  case nOPATMOST:
		w[o[1]] = w[o[2]] >= w[o[3]] ? 1. : 0.;
		o += 4;
		goto top;
	  case nOPGT:
	  case nOPNOTATLEAST:
		w[o[1]] = w[o[2]] > w[o[3]] ? 1. : 0.;
		o += 4;
		goto top;
	  case nOPNE:
	  case nOPNOTEXACTLY:
		w[o[1]] = w[o[2]] != w[o[3]] ? 1. : 0.;
		o += 4;
		goto top;
	  case nOPNOT:
		w[o[1]] = w[o[2]] == 0. ? 1. : 0.;
		o += 3;
		goto top;
#ifdef X64_bit_pointers
	  case OPIMPELSE_align:
	  case OPIFnl0align:
		++o;
		/* no break */
#endif
	  case nOPIMPELSE:
	  case nOPIFnl0:	/* and OPIFSYM */
		pop = (int**)&o[5];
		if (w[o[2]] == 0.)
			++pop;
		o = *pop;
		goto top;
	  Opalign(OPIFnl1align)
	  case nOPIFnl1:
		pop = (int**)&o[6];
		if (w[o[2]] == 0.)
			++pop;
		*(derpblock**)&w[o[5]] = *(derpblock**)&pop[5];
		o = *pop;
		goto top;
	  case nOP_tanh0:
		if ((t = w[o[2]]) >= 175.)
			rv.d = 1.;
		else if (t <= -175.)
			rv.d = -1.;
		else {
			rv.d = tanh(t);
			if (errchk(rv))
				introuble("tanh",t,1);
			}
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_tanh1:
		i = o[1];
		if ((t = w[o[2]]) >= 175.) {
			rv.d = 1.;
			w[i+1] = 0.;
			}
		else if (t <= -175.) {
			rv.d = -1.;
			w[i+1] = 0.;
			}
		else {
			rv.d = tanh(t);
			if (errchk(rv))
				introuble("tanh",t,1);
			if (Partials) {
				tv.d = cosh(t);
				if (errchk(tv))
					introuble("tanh'", t, 2);
				else {
					t1 = 1. / tv.d;
					w[i+1] = t1*t1;
					}
				}
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_tan0:
		rv.d = tan(w[o[2]]);
		if (errchk(rv))
			introuble("tan",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_tan1:
		rv.d = tan(t = w[o[2]]);
		if (errchk(rv))
			introuble("tan",t,1);
		i = o[1];
		if (Partials) {
			tv.d = cos(t);
			if (errchk(tv) || !tv.d)
				introuble("tan'", t, 2);
			else {
				t1 = 1. / tv.d;
				w[i+1] = t1*t1;
				}
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_sqrt0:
		t = w[o[2]];
		if (t < 0.) {
 badsqrt:
			introuble("sqrt",t,1);
			}
		rv.d = sqrt(t);
		if (errchk(rv))
			goto badsqrt;
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_sqrt1:
		t = w[o[2]];
		if (t < 0.)
			goto badsqrt;
		i = o[1];
		rv.d = sqrt(t);
		if (errchk(rv))
			goto badsqrt;
		if (Partials) {
			if (rv.d == 0. && inactive_ew_ASL(ew, o[2]))
				w[i+1] = 0.;
			else if (rv.d <= 0.)
				introuble("sqrt'",t,2);
			else
				w[i+1] = 0.5 / rv.d;
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_sinh0:
		rv.d = sinh(w[o[2]]);
		if (errchk(rv))
			introuble("sinh",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_sinh1:
		rv.d = sinh(t = w[o[2]]);
		if (errchk(rv))
			introuble("sinh",t,1);
		i = o[1];
		if (Partials) {
			tv.d = cosh(t);
			if (errchk(tv))
				introuble("sinh'", t, 2);
			w[i+1] = tv.d;
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_sin0:
		rv.d = sin(w[o[2]]);
		if (errchk(rv))
			introuble("sin",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_sin1:
		rv.d = sin(t = w[o[2]]);
		if (errchk(rv))
			introuble("sin",t,1);
		i = o[1];
		if (Partials) {
			tv.d = cos(t);
			if (errchk(tv))
				introuble("sin'", t, 2);
			w[i+1] = tv.d;
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_log100:
		rv.d = log10(w[o[2]]);
		if (errchk(rv))
			introuble("log10",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_log101:
		rv.d = log10(t = w[o[2]]);
		if (errchk(rv))
			introuble("log10",t,1);
		i = o[1];
		if (Partials) {
			if (!Le10)
				Le10 = 1. / log(10.);
			w[i+1] = Le10 / t;
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_log0:
		rv.d = log(w[o[2]]);
		if (errchk(rv))
			introuble("log",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_log1:
		rv.d = log(t = w[o[2]]);
		if (errchk(rv))
			introuble("log",t,1);
		i = o[1];
		if (Partials)
			w[i+1] = 1. / t;
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_exp:
		rv.d = exp(t = w[o[2]]);
		if (errchk(rv)) {
			if (t >= 0.)
				introuble("exp",t,1);
			else {
				errno_set(0);
				rv.d = 0.;
				}
			}
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_cosh0:
		rv.d = cosh(w[o[2]]);
		if (errchk(rv))
			introuble("cosh",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_cosh1:
		rv.d = cosh(t = w[o[2]]);
		if (errchk(rv))
			introuble("cosh",t,1);
		i = o[1];
		if (Partials) {
			tv.d = sinh(t);
			if (errchk(tv))
				introuble("cosh'", t, 2);
			w[i+1] = tv.d;
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_cos0:
		rv.d = cos(w[o[2]]);
		if (errchk(rv))
			introuble("cos",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_cos1:
		rv.d = cos(t = w[o[2]]);
		if (errchk(rv))
			introuble("cos",t,1);
		i = o[1];
		if (Partials) {
			tv.d = sin(t);
			if (errchk(tv))
				introuble("cos'", t, 2);
			w[i+1] = -tv.d;
			}
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_atanh0:
		t = w[o[2]];
		if (t <= -1. || t >= 1.) {
 bad_atan:
			errno_set(EDOM);
			rv.d = 0.;
			introuble("atanh",t,1);
			}
		rv.d = 0.5*log((1. + t) / (1. - t));
		if (errchk(rv))
			goto bad_atan;
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_atanh1:
		t = w[o[2]];
		if (t <= -1. || t >= 1.)
			goto bad_atan;
		rv.d = 0.5*log((1. + t) / (1. - t));
		if (errchk(rv))
			goto bad_atan;
		w[i = o[1]] = rv.d;
		if (Partials)
			w[i+1] = 1. / (1. - t*t);
		o += 3;
		goto top;
	  case nOP_atan20:
		rv.d = atan2(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv))
			introuble2("atan2",L,R,1);
		w[o[1]] = rv.d;
		o += 4;
		goto top;
	  case nOP_atan21:
		rv.d = atan2(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv))
			introuble2("atan2",L,R,1);
		w[i = o[1]] = rv.d;
		if (Partials && !L && !R && inactive_ew_ASL(ew, o[2]) && inactive_ew_ASL(ew, o[3]))
			w[i+1] = 0.;
		else if (Partials) {
			if ((t = L) < 0.)
				t = -t;
			if ((t1 = R) < 0.)
				t1 = -t1;
			if (t1 >= t) {
				t = L / R;
				t1 = 1. / (1. + t*t);
				w[i+1] = t1 /= R;
				}
			else {
				t = R / L;
				t1 = -1. / (1. + t*t);
				w[i+1] = -t*t1/L;
				}
			}
		o += 4;
		goto top;
	  case nOP_atan22:
		rv.d = atan2(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv))
			introuble2("atan2",L,R,1);
		w[i = o[1]] = rv.d;
		if (Partials && !L && !R && inactive_ew_ASL(ew, o[2]) && inactive_ew_ASL(ew, o[3]))
			w[i+1] = 0.;
		else if (Partials) {
			if ((t = L) < 0.)
				t = -t;
			if ((t1 = R) < 0.)
				t1 = -t1;
			if (t1 >= t) {
				t = L / R;
				t1 = 1. / (1. + t*t);
				w[i+1] = -t*t1/R;
				}
			else {
				t = R / L;
				t1 = -1. / (1. + t*t);
				w[i+1] = t1 / L;
				}
			}
		o += 4;
		goto top;
	  case nOP_atan23:
		rv.d = atan2(L = w[o[2]], R = w[o[3]]);
		if (errchk(rv))
			introuble2("atan2",L,R,1);
		w[i = o[1]] = rv.d;
		if (Partials && !L && !R && inactive_ew_ASL(ew, o[2]) && inactive_ew_ASL(ew, o[3]))
			w[i+1] = w[i+2] = 0.;
		else if (Partials) {
			if ((t = L) < 0.)
				t = -t;
			if ((t1 = R) < 0.)
				t1 = -t1;
			if (t1 >= t) {
				t = L / R;
				t1 = 1. / (1. + t*t);
				w[i+1] = t1 /= R;
				w[i+2] = -t*t1;
				}
			else {
				t = R / L;
				t1 = -1. / (1. + t*t);
				w[i+2] = t1 /= L;
				w[i+1] = -t*t1;
				}
			}
		o += 4;
		goto top;
	  case nOP_atan0:
		rv.d = atan(w[o[2]]);
		if (errchk(rv))
			introuble("atan",w[o[2]],1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_atan1:
		rv.d = atan(t = w[o[2]]);
		if (errchk(rv))
			introuble("atan",t,1);
		i = o[1];
		if (Partials)
			w[i+1] = 1. / (1. + t*t);
		w[i] = rv.d;
		o += 3;
		goto top;
	  case nOP_asinh0:
		t = t0 = w[o[2]];
		if ((sign = t < 0.))
			t = -t;
		rv.d = log(t + (t1 = sqrt(t*t + 1.)));
		if (errchk(rv))
			introuble("asinh",t0,1);
		if (sign)
			rv.d = -rv.d;
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_asinh1:
		t = t0 = w[o[2]];
		if ((sign = t < 0.))
			t = -t;
		rv.d = log(t + (t1 = sqrt(t*t + 1.)));
		if (errchk(rv))
			introuble("asinh",t0,1);
		if (sign)
			rv.d = -rv.d;
		w[i = o[1]] = rv.d;
		if (Partials)
			w[i+1] = 1. / t1;
		o += 3;
		goto top;
	  case nOP_asin0:
		rv.d = asin(t = w[o[2]]);
		if (errchk(rv))
			introuble("asin",t,1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_asin1:
		rv.d = asin(t = w[o[2]]);
		if (errchk(rv))
			introuble("asin",t,1);
		w[i = o[1]] = rv.d;
		if (Partials) {
			t1 = 1. - t*t;
			if (t1 == 0. && inactive_ew_ASL(ew, o[2]))
				w[i+1] = 0.;
			else {
				if (t1 <= 0.)
					introuble("asin'",t,2);
				w[i+1] = 1. / sqrt(t1);
				}
			}
		o += 3;
		goto top;
	  case nOP_acosh0:
		if ((t = w[o[2]]) < 1.) {
 bad_acosh:
			errno_set(EDOM);
			rv.d = t1 = 0.;
			introuble("acosh",t,1);
			}
		rv.d = log(t + sqrt(t*t - 1.));
		if (errchk(rv))
			goto bad_acosh;
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_acosh1:
		if ((t = w[o[2]]) < 1.)
			goto bad_acosh;
		rv.d = log(t + (t1 = sqrt(t*t - 1.)));
		if (errchk(rv))
			goto bad_acosh;
		w[i = o[1]] = rv.d;
		if (Partials) {
			if (t1 == 0. && inactive_ew_ASL(ew, o[2]))
				w[i+1] = 0.;
			else {
				if (t1 <= 0.)
					introuble("acosh'",t,2);
				w[i+1] = 1. / t1;
				}
		}
		o += 3;
		goto top;
	  case nOP_acos0:
		rv.d = acos(t = w[o[2]]);
		if (errchk(rv))
			introuble("acos",t,1);
		w[o[1]] = rv.d;
		o += 3;
		goto top;
	  case nOP_acos1:
		rv.d = acos(t = w[o[2]]);
		if (errchk(rv))
			introuble("acos",t,1);
		w[i = o[1]] = rv.d;
		if (Partials) {
			t1 = 1. - t*t;
			if (t1 == 0. && inactive_ew_ASL(ew, o[2]))
				w[i+1] = 0.;
			else {
				if (t1 <= 0.)
					introuble("acos'",t,2);
				w[i+1] = -1. / sqrt(t1);
				}
			}
		o += 3;
		goto top;
	  case nOPSUMLIST:
		n = o[2];
		j = 3;
		rv.d = 0.;
		for(k = j + n; j < k; ++j)
			rv.d += w[o[j]];
		w[o[1]] = rv.d;
		o += k;
		goto top;
	  case nOPintDIV:
		L = w[o[2]];
		if (!(R = w[o[3]]))
			zero_div(L, " div ");
		w[o[1]] = (L /= R) >= 0. ? floor(L) : ceil(L);
		o += 4;
		goto top;
	  case nOPprecision:
		R = w[o[3]];
		/* 17 or more significant digits leave a double unchanged; */
		/* buf, too short for them, holds what g_fmtp writes for fewer. */
		if (!(R < 17.))	/* also R NaN */
			w[o[1]] = w[o[2]];
		else {
			g_fmtp(buf, w[o[2]], R > -1. ? (int)R : -1);
			w[o[1]] = strtod(buf, (char**)0);
			}
		o += 4;
		goto top;
	  case nOPround:
		w[o[1]] = Round(w[o[2]], w[o[3]]);
		o += 4;
		goto top;
	  case nOPtrunc:
		L = w[o[2]];
		if (!(R = w[o[3]]))
			rv.d = L >= 0. ? floor(L) : ceil(L);
		else {
			rv.d = Round(L, prec = (int)R);
			if (rv.d != L) {
				R = 0.5*mypow(10., (real)-prec);
				rv.d = Round(L > 0 ? L - R : L + R, prec);
				}
			}
		w[o[1]] = rv.d;
		o += 4;
		goto top;
	  case nOPCOUNT:
		n = o[2];
		j = 3;
		rv.d = 0.;
		for(k = j + n; j < k; ++j)
			if (w[o[j]] != 0.)
				++rv.d;
		w[o[1]] = rv.d;
		o += k;
		goto top;
	  case nOPNUMBEROF:
	  case nOPNUMBEROFs:	/* TEMPORARY */
		/* o[1] result, o[2] = n operands in o[3] .. o[n+2]: */
		/* count those after the first equal to the first; */
		/* the operation takes n + 3 ints */
		n = o[2];
		t = w[o[3]];
		j = 4;
		rv.d = 0.;
		for(k = n + 3; j < k; ++j)
			if (w[o[j]] == t)
				++rv.d;
		w[o[1]] = rv.d;
		o += k;
		goto top;
	  Opalign(OPPLTERM0align)
	  case nOPPLTERM0:
		i = o[1];
		R = w[o[2]];
		o += 3;
		p = (plterm*)o;
		n = p->n;
		z = p->z;
		bs = p->bs;
		o = (int*)&bs[2*n-1];
		bs += z;
		z >>= 1;
		if (R >= 0) {
			n -= z;
			if (n <= 1 || R <= bs[1]) {
				w[i] = R**bs;
				goto top;
				}
			for(t = bs[0]*bs[1]; --n > 1 && R > bs[3]; bs += 2)
				t += (bs[3]-bs[1])*bs[2];
			w[i] = t + (R-bs[1])*(w[i+1] = bs[2]);
			goto top;
			}
		if (z <= 0) {
			w[i] = R*(w[i+1] = bs[0]);
			goto top;
			}
		for(t = bs[0]*bs[-1]; --z > 0 && R < bs[-3]; bs -= 2) {
			t += bs[-2]*(bs[-3] - bs[-1]);
			}
		w[i] = t + (R - bs[-1])*bs[-2];
		goto top;
	  Opalign(OPPLTERM1align)
	  case nOPPLTERM1:
		i = o[1];
		R = w[o[2]];
		o += 3;
		p = (plterm*)o;
		n = p->n;
		z = p->z;
		bs = p->bs;
		o = (int*)&bs[2*n-1];
		bs += z;
		z >>= 1;
		if (R >= 0) {
			n -= z;
			if (n <= 1 || R <= bs[1]) {
				w[i] = R*(w[i+1] = *bs);
				goto top;
				}
			for(t = bs[0]*bs[1]; --n > 1 && R > bs[3]; bs += 2)
				t += (bs[3]-bs[1])*bs[2];
			w[i] = t + (R-bs[1])*(w[i+1] = bs[2]);
			goto top;
			}
		if (z <= 0) {
			w[i] = R*(w[i+1] = bs[0]);
			goto top;
			}
		for(t = bs[0]*bs[-1]; --z > 0 && R < bs[-3]; bs -= 2) {
			t += bs[-2]*(bs[-3] - bs[-1]);
			}
		w[i] = t + (R - bs[-1])*(w[i+1] = bs[-2]);
		goto top;
	  case nOPANDLIST:
		k = 3 + o[2];
		for(i = 3; i < k; ++i) {
			if (!w[o[i]]) {
				w[o[1]] = 0.;
				o += k;
				goto top;
				}
			}
		w[o[1]] = 1.;
		o += k;
		goto top;
	  case nOPORLIST:
		k = 3 + o[2];
		for(i = 3; i < k; ++i) {
			if (w[o[i]]) {
				w[o[1]] = 1.;
				o += k;
				goto top;
				}
			}
		w[o[1]] = 0.;
		o += k;
		goto top;
	  case nOP_IFF:
		i = w[o[2]] != 0.;
		j = w[o[3]] != 0.;
		w[o[1]] = i == j ? 1. : 0.;
		o += 4;
		goto top;
	  case nOPALLDIFF:
		n = o[2];
		bs = rbuf;
		if (n > sizeof(rbuf)/sizeof(real))
			bs = (real*)Malloc(n*sizeof(real));
		for(i = 0; i < n; ++i)
			bs[i] = w[o[i+3]];
		t = 1.;
		if (setjmp(J.jb)) {
			t = 0.;
			goto alldiff_done;
			}
		qsortv(bs, n, sizeof(real), rcompj, &J);
 alldiff_done:	if (bs != rbuf)
			free(bs);
		w[o[1]] = t;
		o += n + 3;
		goto top;
	  case nOPSOMESAME:
		n = o[2];
		bs = rbuf;
		if (n > sizeof(rbuf)/sizeof(real))
			bs = (real*)Malloc(n*sizeof(real));
		for(i = 0; i < n; ++i)
			bs[i] = w[o[i+3]];
		t = 0.;
		if (setjmp(J.jb)) {
			t = 1.;
			goto alldiff_done;
			}
		qsortv(bs, n, sizeof(real), rcompj, &J);
		goto alldiff_done;
	  case OP2POW0:
		L = w[o[2]];
		w[o[1]] = L*L;
		o += 3;
		goto top;
	  case OP2POW1:
		L = w[o[2]];
		w[i = o[1]] = L*L;
		w[i+1] = L + L;
		o += 3;
		goto top;
#ifdef X64_bit_pointers
	  case OPCPOWalign:
		R = w[o[1]];
		rp = (real*)&o[2];
		goto more_CPOW;
#endif
	  case nOPCPOW:
		rp = (real*)&o[1];
		R = w[o[5]];
 alignarg(more_CPOW:)
		L = rp[0];
		rv.d = mypow(L, R);
		t = 0.;
		if (errchk(rv)) {
#ifdef WANT_INFNAN
			if (!L && R < 0.) {
				errno_set(0);
				rv.d = Infinity;
				goto cpow_store;
				}
#endif
			introuble2("pow",L,R,1);
			}
		if (Partials) {
			t = rp[1];
			if (L > 0.)
				t *= rv.d;
			else if (L < 0. && fixed_exponent_ASL(ew, *o == OPCPOWalign ? o[1] : o[5], R))
				t = 0.;
			else if (L < 0.) {
	#if defined(WANT_INFNAN) && defined(QNaN0)
				U u;
				u.u[0] = QNaN0;
				u.u[1] = QNaN1;
				t = u.d;
	#else
				introuble2("pow'",L,R,2);
	#endif
				}
			}
#ifdef WANT_INFNAN
 cpow_store:
#endif
		w[i = o[6]] = rv.d;
		w[i+1] = t;
		o += 7;
		goto top;

	  /* signpow(L, 2) = |L|*L, derivative 2|L| (cf. OP2POW0, OP2POW1) */
	  case OP2signpow0:
		t = L = w[o[2]];
		if (t < 0.)
			t = -t;
		w[o[1]] = t*L;
		o += 3;
		goto top;
	  case OP2signpow1:
		t = L = w[o[2]];
		if (t < 0.)
			t = -t;
		w[i = o[1]] = t*L;
		w[i+1] = t + t;
		o += 3;
		goto top;

	  /* signpow(L, R) with constant base L: the layout of nOPCPOW; */
	  /* rp[1] = log(|L|) (0 for L = 0), and d/dR = rp[1]*value. */
#ifdef X64_bit_pointers
	  case OPCsignpowalign:
		R = w[o[1]];
		rp = (real*)&o[2];
		goto more_Csignpow;
#endif
	  case nOPCsignpow:
		rp = (real*)&o[1];
		R = w[o[5]];
 alignarg(more_Csignpow:)
		L = rp[0];
		t0 = L < 0. ? -L : L;
		rv.d = mypow(t0, R);
		t = 0.;
		if (errchk(rv)) {
#ifdef WANT_INFNAN
			if (!L && R < 0.) {
				errno_set(0);
				rv.d = Infinity;
				goto csignpow_store;
				}
#endif
			introuble2("signpow",L,R,1);
			}
		if (L < 0.)
			rv.d = -rv.d;
		if (Partials)
			t = rp[1] * rv.d;
#ifdef WANT_INFNAN
 csignpow_store:
#endif
		w[i = o[6]] = rv.d;
		w[i+1] = t;
		o += 7;
		goto top;

	  case OPFUNCALL0:
		wdf = 0;
		goto more_func;

	  case OPFUNCALL1:
		wdf = Partials;
 more_func:
		k = o[1];
		al = ew->al + o[2];
		fi = (func_info*)al->f;
		o += 3;
		if ((n = al->nr)) {
			rp = al->ra;
			for(i = 0; i < n; ++i)
				*rp++ = w[*o++];
			al->derivs = 0;
			if (wdf) {
				al->derivs = rp = w + k + 1;
				for(i = 0; i < n; ++i)
					rp[i] = 0.;
				}
			}
		if ((n = al->n - n)) {
			sa = al->sa;
			for(i = 0; i < n; ++i)
				*sa++ = *(char**)&w[*o++];
			}
		al->Errmsg = 0;
		T.u.prev = 0;
		al->TMI = &T;
		w[k] = (*fi->funcp)(al);
		errno_set(0);
		if ((s = al->Errmsg))
			fintrouble_ASL(ew, fi, s, &T);
		for(T1 = T.u.prev; T1; T1 = T1prev) {
			T1prev = T1->u.prev;
			free(T1);
			}
		goto top;

	  case nOPHOL:
		*(char**)&w[o[1]] = (char*)(o+3);
		o += o[2];
		goto top;

	  /*case nOPVARVAL: accessed directly */
	  case OPCOPY:
		w[o[1]] = w[o[2]];
		o += 3;
		goto top;

	  case OPCOPYSYM:
		*(char**)&w[o[1]] = *(char**)&w[o[2]];
		o += 3;
		goto top;

	  case OPGOTO:
	  case OPNEXTBLK:
		o = *(int**)(o+1);	/* for chaining blocks of code */
		goto top;

#ifdef X64_bit_pointers
	  case OPGOTOalign:
	  case OPNEXTBLKalign:
		o = *(int**)(o+2);
		goto top;
#endif

	  case nOP_logistic0:
		t = w[o[2]];
		t1 = exp(-t);
		rv.d = t1;	/* errchk tests the exp result (rv was unset) */
		if (errchk(rv)) {
			errno_set(0);
			t1 = t < 0. ? 0. : 1;
			}
		else
			t1 = 1. / (1. + t1);
		w[o[1]] = t1;
		o += 3;
		goto top;

	  case nOP_logistic1:
		t = w[o[2]];
		t1 = exp(-t);
		rv.d = t1;	/* errchk tests the exp result (rv was unset) */
		if (errchk(rv)) {
			errno_set(0);
			t = t < 0. ? 0. : 1.;
			t1 = 0.;	/* saturated: zero derivative, not 0*Inf */
			}
		else
			t = 1. / (1. + t1);
		i = o[1];
		if (Partials)
			w[i+1] = (t*t1) * t;
		w[i] = t;
		o += 3;
		goto top;

	/* signpow(L,R) = sign(L)*|L|^R, variants as chosen in fg_read.c: */
	/* 0 no derivatives; 1 w.r.t. L in w[i+1]; 2 w.r.t. R in w[i+1]; */
	/* 3 both, w[i+1] w.r.t. L and w[i+2] w.r.t. R; 4 w.r.t. L with R */
	/* a constant integer.  A zero base jumps past pow() to spzN and */
	/* on to the derivative code: it must not return, which made this */
	/* value that of the whole expression and skipped the rest (#68). */
	/* With a fixed-variable mask, a zero base that depends on fixed */
	/* variables only and 0 < R < 1, where the partials are infinite, */
	/* goes to fixed_signpow instead (specifications.md, 2.9). */
	  case nOPsignpow0:
		R = w[o[3]];
		i = o[1];
		t0 = L = w[o[2]];
		t = 1.;
		if (L <= 0.) {
			if (!L) {
				if (R < 0.) {
#ifdef WANT_INFNAN
					errno_set(0);
					rv.d = w[i] = Infinity;
					goto spz1;
#else
					introuble2("signpow",L,R,1);
#endif
					}
				if (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2]))
					goto fixed_signpow;
				rv.d = w[i] = R ? 0. : 1.;
				goto spz1;
				}
			t = -1.;
			t0 = -t0;
			}
		rv.d = w[i] = t*pow(t0, R);
		if (errchk(rv))
			introuble2("signpow",L,R,1);
 spz1:	/* zero base: no return, the rest of the expression follows */
		o += 4;
		goto top;

	  case nOPsignpow1:
		R = w[o[3]];
		i = o[1];
		t0 = L = w[o[2]];
		t = 1.;
		if (L <= 0.) {
			if (!L) {
				if (R < 0.) {
#ifdef WANT_INFNAN
					errno_set(0);
					rv.d = w[i] = Infinity;
					goto spz2;
#else
					introuble2("signpow",L,R,1);
#endif
					}
				if (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2]))
					goto fixed_signpow;
				rv.d = w[i] = R ? 0. : 1.;
				goto spz2;
				}
			t = -1.;
			t0 = -t0;
			}
		rv.d = w[i] = t*pow(t0, R);
		if (errchk(rv))
			introuble2("signpow",L,R,1);
 spz2:	/* zero base: no return, the rest of the expression follows */
		if (Partials) {
			if (t0 > 0.)
				w[i+1] = R * (rv.d/L);
			else if (L != 0.)
				introuble2("signpow'",L,R,2);
			else {
				if (R > 1.)
					w[i+1] = 0.;
				else if (R == 1.) {
					w[i+1] = 1.;
					}
				else
#ifdef WANT_INFNAN
					w[i+1] = Infinity;
#else
					introuble2("signpow'",L,R,2);
#endif
				}
			}
		o += 4;
		goto top;

	  case nOPsignpow2:
		R = w[o[3]];
		i = o[1];
		t0 = L = w[o[2]];
		t = 1.;
		if (L <= 0.) {
			if (!L) {
				if (R < 0.) {
#ifdef WANT_INFNAN
					errno_set(0);
					rv.d = w[i] = Infinity;
					goto spz3;
#else
					introuble2("signpow",L,R,1);
#endif
					}
				if (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2]))
					goto fixed_signpow;
				rv.d = w[i] = R ? 0. : 1.;
				goto spz3;
				}
			t = -1.;
			t0 = -t0;
			}
		rv.d = w[i] = t*pow(t0, R);
		if (errchk(rv))
			introuble2("signpow",L,R,1);
 spz3:	/* zero base: no return, the rest of the expression follows */
		if (Partials) {
			if (t0 > 0.) {
				t1 = log(t0);
				w[i+1] = t1 * rv.d;
				}
			else if (L != 0.)
				introuble2("signpow'",L,R,2);
			else {
				if (R > 1.)
					w[i+1] = 0.;
				else if (R == 1.)
					w[i+1] = 0.;
				else
#ifdef WANT_INFNAN
					w[i+1] = negInfinity;
#else
					introuble2("signpow'",L,R,2);
#endif
				}
			}
		o += 4;
		goto top;

	  case nOPsignpow3:
		R = w[o[3]];
		i = o[1];
		t0 = L = w[o[2]];
		t = 1.;
		if (L <= 0.) {
			if (!L) {
				if (R < 0.) {
#ifdef WANT_INFNAN
					errno_set(0);
					rv.d = w[i] = Infinity;
					goto spz4;
#else
					introuble2("signpow",L,R,1);
#endif
					}
				if (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2]))
					goto fixed_signpow;
				rv.d = w[i] = R ? 0. : 1.;
				goto spz4;
				}
			t = -1.;
			t0 = -t0;
			}
		rv.d = w[i] = t*pow(t0, R);
		if (errchk(rv))
			introuble2("signpow",L,R,1);
 spz4:	/* zero base: no return, the rest of the expression follows */
		if (Partials) {
			if (t0 > 0.) {
				t1 = log(t0);
				w[i+1] = R * (rv.d/L);
				w[i+2] = t1 * rv.d;
				}
			else if (L != 0.)
				introuble2("signpow'",L,R,2);
			else {
				if (R > 1.)
					w[i+1] = w[i+2] = 0.;
				else if (R == 1.) {
					w[i+1] = 1.;
					w[i+2] = 0.;
					}
				else
#ifdef WANT_INFNAN
					{
					w[i+1] = Infinity;
					w[i+2] = negInfinity;
					}
#else
					introuble2("signpow'",L,R,2);
#endif
				}
			}
		o += 4;
		goto top;

	  case nOPsignpow4:
		R = w[o[3]];
		/* R = constant integer */
		i = o[1];
		t0 = L = w[o[2]];
		t = 1.;
		if (L <= 0.) {
			if (!L) {
				if (R < 0.) {
#ifdef WANT_INFNAN
					errno_set(0);
					rv.d = w[i] = Infinity;
					goto spz5;
#else
					introuble2("signpow",L,R,1);
#endif
					}
				if (R > 0. && R < 1. && inactive_ew_ASL(ew, o[2]))
					goto fixed_signpow;
				rv.d = w[i] = R ? 0. : 1.;
				goto spz5;
				}
			t = -1.;
			t0 = -t0;
			}
		rv.d = w[i] = t*pow(t0, R);
		if (errchk(rv))
			introuble2("signpow",L,R,1);
 spz5:	/* zero base: no return, the rest of the expression follows */
		if (Partials) {
			if (L != 0.)
				w[i+1] = R * (rv.d/L);
			else {
				if (R > 1.)
					w[i+1] = 0.;
				else if (R == 1.) {
					w[i+1] = 1.;
					}
				else
#ifdef WANT_INFNAN
					w[i+1] = Infinity;
#else
					introuble2("signpow'",L,R,2);
#endif
				}
			}
		o += 4;
		goto top;

 fixed_signpow:
		/* Zero base, 0 < R < 1, base inactive: the value is 0; the */
		/* partial in the base is infinite but multiplies only fixed */
		/* directions, so it is set to 0; the partial in R is 0, since */
		/* signpow(0,R) = 0 for every R > 0.  For R >= 1 the code above */
		/* gives the ordinary finite partials.  Like spzN, this does */
		/* not return: more of the expression may follow. */
		w[i] = 0.;
		if (*o != nOPsignpow0 && Partials) {
			w[i+1] = 0.;
			if (*o == nOPsignpow3)
				w[i+2] = 0.;
			}
		o += 4;
		goto top;

	  default:
		fprintf(Stderr, "\nUnexpected opno %d in eval1_ASL()\n", *o);
		fflush(Stderr);
		exit(1);
	  }
 done:
	return rv.d;
	}

 static void
comeval(EvalWorkspace *ew, int i, int ie)
{
	ASL_fg *asl;
	cexp *ce, *cx0;
	int *o;
	int had, r;
	lincoef *lc, *lce;
	linpart *lp;
	real *dv, t, *w;

	asl = (ASL_fg*)ew->asl;
	cx0 = cexps;
	w = ew->w;
	dv = (real*)ew->dv;
	r = had = 0;
	if (!ew->wantderiv) {	/* partials may be skipped: see derivs_again() */
		r = i < comb ? ASL_noderiv_x
			: i < combc ? ASL_noderiv_c : ASL_noderiv_o;
		/* had: the range was already marked at this x (an */
		/* earlier evaluation of it skipped partials or ended */
		/* by an error); this one cannot take that mark away */
		had = ew->x0kind & r;
		/* r set before the loop: kept if an error ends it */
		ew->x0kind = (ew->x0kind | r) & ~ASL_partials_skipped;
		}
	do {
		ce = cx0 + i;
		o = ce->o.e;
		if (*o == nOPRET)
			t = w[o[1]];
		else {
			ew->cv_index = i + 1;
			t = eval1(o, ew);
			}
		if ((lp = ce->lp)) {
			lc = lp->lc;
			lce = lc + lp->n;
			do t += lc->coef * w[lc->varno];
			   while(++lc < lce);
			}
		dv[i] = t;
		} while(++i < ie);
	ew->cv_index = 0;
	if (r && !had && !(ew->x0kind & ASL_partials_skipped))
		ew->x0kind &= ~r;	/* nothing skipped: partials complete */
	}

 static void
com1eval(EvalWorkspace *ew, int i, int n)
{
	ASL_fg *asl;
	cexp1 *ce, *cee;
	int *o;
	lincoef *lc, *lce;
	linpart *lp;
	real *dv, t, *w;

	asl = (ASL_fg*)ew->asl;
	ce = cexps1 + i;
	cee = ce + n;
	w = ew->w;
	dv = (real*)ew->dv1 + i;
	i += ncom0;
	do {
		ew->cv_index = ++i;
		o = ce->o.e;
		if (*o == nOPRET)
			t = w[o[1]];
		else
			t = eval1(o, ew);
		if ((lp = ce->lp)) {
			lc = lp->lc;
			lce = lc + lp->n;
			do t += lc->coef * w[lc->varno];
			   while(++lc < lce);
			}
		*dv++ = t;
		} while(++ce < cee);
	ew->cv_index= 0;
	}

#ifdef DERPDEBUG
/*DEBUG*/ int derpzork, derpzork0, derpzork1;
#endif

 static void
derpropa(derpblock *db, uint a0, real *s, real *w, real f)
{
	derp *d, *de;
	real t;
	size_t n;
	uint a;

	d = db->d0;
	s[d->b] = f;
#ifdef DERPDEBUG
	printf("derpropa call %d:\n", ++derpzork0);
#endif
	for(;;) {
		for(de = db->de; d < de; ++d) {
#ifdef DERPDEBUG
/*DEBUG*/		if (++derpzork == derpzork1)
/*DEBUG*/			printf("derpzork = %d\n", derpzork);
#endif
			t = s[d->b] * w[d->c];
			if ((a = d->a) >= a0) {
#ifdef DERPDEBUG
/*DEBUG*/			printf("%d\ts[%d] := s[%d]*w[%d] = %g * %g = %g\n",
/*DEBUG*/				derpzork, d->a, d->b, d->c, s[d->b], w[d->c], t);
#endif
				s[a] = t;
				}
			else {
				s[a] += t;
#ifdef DERPDEBUG
/*DEBUG*/			printf("%d\ts[%d] += s[%d]*w[%d] = %g * %g ==> %g\n",
/*DEBUG*/				derpzork, d->a, d->b, d->c, s[d->b], w[d->c], s[a]);
#endif
				}
			}
		if (!(n = db->nxt))
			break;
		if (!(db = db->next)) {
			if (!(db = *(derpblock**)&w[n]))
				break;
			}
		d = db->d0;
		}
	}

 static void
dv_funnel(ASL_fg *asl, EvalWorkspace *ew, cexp **dvf)
{
	cexp *ce;
	derp *d, *de;
	derpblock *db, *db1;
	int n, *vr, *vre;
	real *s, *w;
	uint a;

	w = ew->w;
	s = ew->derps;
	a = asl->i.maxvar;
	while((ce = *dvf++)) {
		db = ce->db;
		if ((vr = ce->vref)) {
			n = vr[0];
			vr += 3;
			vre = vr + n;
			do s[*vr] = 0.;
			   while(++vr < vre);
			}
		derpropa(db, a, s, w, 1.);
		db = ce->dbf;
		d = db->d0;
		de = db->de;
		for(;;) {
			while(d < de) {
				w[d->c] = s[d->a];
				++d;
				}
			if (!db->nxt)
				break;
			if ((db1 = db->next))
				db = db1;
			else
				db = *(derpblock**)&w[db->nxt];
			d = db->d0;
			de = db->de;
			}
		}
	}

 static int
x0_check1(EvalWorkspace *ew, const real *X)
{
	ASL_fg *asl;
	int i, nv, *vm;
	real *vscale, *w;

	asl = (ASL_fg*)ew->asl;
	if (x0len == 0) {
		ew->x0kind = 0;
		return 0;
		}
	if (ew->x0kind == ASL_first_x || (ew->x0kind & ASL_redo_x)
	 || memcmp(ew->Lastx, X, x0len)) {
		++ew->stats.newx;
		if (ew->Derrs)
			deriv_errclear_ASL(ew);
		if (ew->Lastx != X)
			memcpy(ew->Lastx, X, x0len);
		++ew->nxval;
		nv = n_var;
		vscale = asl->i.vscale;
		w = ew->w;
		i = 0;
		if ((vm = asl->i.vmap)) {
			if (vscale)
				for(; i < nv; ++i)
					w[vm[i]] = vscale[i] * X[i];
			else
				for(; i < nv; ++i)
					w[vm[i]] = X[i];
			}
		else if (vscale)
				for(; i < nv; ++i)
					w[i] = vscale[i] * X[i];
		/* else Lastx == w */
		/* ASL_redo_x until the shared defined variables are */
		/* computed: after an error there, a call at this x */
		/* computes them again and reports the error again */
		ew->x0kind = asl->i.x0kindinit | ASL_redo_x;
		if (comb)
			comeval(ew, 0, comb);
		ew->x0kind &= ~ASL_redo_x;
		return 1;
		}
	++ew->stats.oldx;
	return 0;
	}

/* Called by the derivative routines when shared defined variables at
 * Lastx were computed with want_deriv = 0 and want_deriv is now
 * nonzero, and that evaluation skipped partial derivatives (see
 * Partials): they are missing.  comeval records this per range (set
 * by a value call in a solver's function-only step; a range whose
 * evaluation skipped nothing is not marked): ASL_noderiv_x for those
 * used by all functions (comb), ASL_noderiv_c for those used only by
 * the constraints (comb to combc), ASL_noderiv_o for those used only
 * by the objectives (combc to ncom0).  Compute them again with
 * partials, at most once per x: the comb range and the caller's own
 * side (obj nonzero: the objectives'), each if marked; the other side
 * is left for its own derivative routines, so that an error there is
 * not reported by a function that does not use it.  The funnels
 * follow.  w holds x, so the caller's X is not used.  The caller
 * sets ew->co_index to the function it serves, under which a
 * derivative error in a shared variable is recorded.  After an error
 * here, the bits stay set and the next call at x computes them
 * again.  Objectives and constraints whose evaluation with
 * want_deriv = 0 skipped partials are not recorded as evaluated
 * (noxval, ncxval, ASL_have_conval), so the derivative routines
 * evaluate them again; the others are, as with want_deriv nonzero,
 * since w then holds all their partials.  ASL_have_conval
 * covers all rows of a conval call: if one row skipped partials,
 * jac1val evaluates every row of n_conjac again, while con1grd
 * evaluates only a row that skipped some (ncxval).
 * All of this assumes want_deriv nonzero at the derivative call, as
 * the derivative routines require: called with want_deriv = 0, they
 * do not come here, and an evaluation of their own (at a new x, or
 * again after a value call that skipped partials) skips the same
 * partials, so their results are wrong and no error is reported. */
 static void
derivs_again(EvalWorkspace *ew, int obj)
{
	ASL_fg *asl;
	int k, m;

	asl = (ASL_fg*)ew->asl;
	k = ew->x0kind;
	m = obj ? ASL_noderiv_o : ASL_noderiv_c;
	if (k & ASL_noderiv_x)
		comeval(ew, 0, comb);
	if (k & m) {
		if (obj)
			comeval(ew, combc, ncom0);
		else
			comeval(ew, comb, combc);
		}
	ew->x0kind = (k & ~(ASL_noderiv_x | m)) | (asl->i.x0kindinit
		& (ASL_need_comba | ASL_need_comca | ASL_need_comoa));
	}

 int
x1known_ew_ASL(EvalWorkspace *ew, const real *X, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	int ij, rc;

	asl = (ASL_fg*)ew->asl;
	rc = 1;
	if (ew->x0kind & ASL_xknown_ignore)
		goto ret;
	Jsave = ew->err_jmpw;
	if (nerror && *nerror >= 0) {
		ew->err_jmpw = &err_jmp0;
		ij = setjmp(err_jmp0.jb);
		if ((*nerror = ij))
			goto done;
		}
	errno = 0;	/* in case f77 set errno opening files */
	ew->co_index = nlo ? -1 : 0;
	rc = x0_check1(ew, X);
	ew->x0kind |= ASL_x_known;
 done:
	ew->err_jmpw = Jsave;
 ret:
	return rc;
	}

 real
obj1val_ew_ASL(EvalWorkspace *ew, int nobj, const real *X, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	cde *d;
	int *c1, ij, j1, kv, nc1, *o, *vmi;
	ograd *gr;
	real f, *vscale;

	asl = (ASL_fg*)ew->asl;
	Jsave = ew->err_jmpw;
	if (nerror && *nerror >= 0) {
		ew->err_jmpw = &err_jmp0;
		ij = setjmp(err_jmp0.jb);
		if ((*nerror = ij)) {
			f = 0.;
			goto done;
			}
		}
	errno = 0;	/* in case f77 set errno opening files */
	++ew->stats.objval;
	ew->co_index = -(nobj + 1);
	if (!(ew->x0kind & ASL_x_known))
		x0_check1(ew,X);
	if (ew->x0kind & ASL_need_objcom) {
		if (combc < ncom0)
			comeval(ew, combc, ncom0);
		ew->x0kind &= ~ASL_need_objcom;
		}
	ew->x0kind &= ~ASL_partials_skipped;
	if ((c1 = asl->i.o_cexp1st_) && (nc1 = c1[nobj+1] - c1[nobj]))
		com1eval(ew, c1[nobj], nc1);
	d = obj_de + nobj;
	o = d->o.e;
	if (*o == nOPRET)
		f = ew->w[o[1]];
	else
		f = eval1(o, ew);
	ew->noxval[nobj] = ew->nxval;
	if (ew->x0kind & ASL_partials_skipped)	/* not evaluated for obj1grd */
		ew->noxval[nobj] = ew->nxval - 1;
	kv = 0;
	vmi = 0;
	if ((vscale = asl->i.vscale))
		kv = 2;
	if (asl->i.vmap) {
		vmi = get_vminv_ASL((ASL*)asl);
		++kv;
		}
	gr = Ograd[nobj];
	switch(kv) {
	  case 3:
		for(; gr; gr = gr->next) {
			j1 = vmi[gr->varno];
			f += X[j1] * vscale[j1] * gr->coef;
			}
		break;
	  case 2:
		for(; gr; gr = gr->next) {
			j1 = gr->varno;
			f += X[j1] * vscale[j1] * gr->coef;
			}
		break;
	  case 1:
		for(; gr; gr = gr->next)
			f += X[vmi[gr->varno]] * gr->coef;
		break;
	  case 0:
		for(; gr; gr = gr->next)
			f += X[gr->varno] * gr->coef;
	  }
 done:
	ew->err_jmpw = Jsave;
	return f;
	}

 real
con1ival_ew_ASL(EvalWorkspace *ew, int ncon, const real *X, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	cde *d;
	cgrad *gr, **gr0;
	int *c1, ij, j1, kv, nc1, *o, *vmi;
	real *cscale, f, *vscale;

	asl = (ASL_fg*)ew->asl;
	Jsave = ew->err_jmpw;
	if (nerror && *nerror >= 0) {
		ew->err_jmpw = &err_jmp0;
		ij = setjmp(err_jmp0.jb);
		if ((*nerror = ij)) {
			f = 0.;
			goto done;
			}
		}
	errno = 0;	/* in case f77 set errno opening files */
	++ew->stats.conival;
	ew->co_index = ncon;
	if (!(ew->x0kind & ASL_x_known))
		x0_check1(ew,X);
	if (ew->x0kind & ASL_need_concom) {
		if (comb < combc)
			comeval(ew, comb, combc);
		ew->x0kind &= ~ASL_need_concom;
		}
	ew->x0kind &= ~ASL_partials_skipped;
	if ((c1 = asl->i.c_cexp1st_) && (nc1 = c1[ncon+1] - c1[ncon]))
		com1eval(ew, c1[ncon], nc1);
	d = con_de + ncon;
	o = d->o.e;
	if (*o == nOPRET)
		f = ew->w[o[1]];
	else
		f = eval1(o, ew);
	ew->ncxval[ncon] = ew->nxval;
	if (ew->x0kind & ASL_partials_skipped) { /* not evaluated for con1grd */
		ew->ncxval[ncon] = ew->nxval - 1;
		ew->x0kind &= ~ASL_have_conval;
		}
	kv = 0;
	vmi = 0;
	if ((vscale = asl->i.vscale))
		kv = 2;
	if (asl->i.vmap) {
		vmi = get_vminv_ASL((ASL*)asl);
		++kv;
		}
	if (!(gr0 = asl->i.Cgrad0))
		asl->i.Cgrad0 = gr0 = asl->i.Cgrad_;
	gr = gr0[ncon];
	switch(kv) {
	  case 3:
		for(; gr; gr = gr->next) {
			j1 = vmi[gr->varno];
			f += X[j1] * vscale[j1] * gr->coef;
			}
		break;
	  case 2:
		for(; gr; gr = gr->next) {
			j1 = gr->varno;
			f += X[j1] * vscale[j1] * gr->coef;
			}
		break;
	  case 1:
		for(; gr; gr = gr->next)
			f += X[vmi[gr->varno]] * gr->coef;
		break;
	  case 0:
		for(; gr; gr = gr->next)
			f += X[gr->varno] * gr->coef;
	  }
	if ((cscale = asl->i.cscale))
		f *= cscale[ncon];
 done:
	ew->err_jmpw = Jsave;
	return f;
	}

 void
con1val_ew_ASL(EvalWorkspace *ew, const real *X, real *F, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	cde *d, *d0;
	cgrad *gr, **gr0;
	int *c1, *cm, i, j, j1, k, kv, nc1, *o, skipped, *vmi;
	real *cscale, f, *vscale, *w;

	asl = (ASL_fg *)ew->asl;
	Jsave = ew->err_jmpw;
	if (nerror && *nerror >= 0) {
		ew->err_jmpw = &err_jmp0;
		i = setjmp(err_jmp0.jb);
		if ((*nerror = i))
			goto done;
		}
	errno = 0;	/* in case f77 set errno opening files */
	++ew->stats.conval;
	j = n_conjac[0];
	cm = asl->i.cmap;
	if (!(ew->x0kind & ASL_x_known)) {
		ew->co_index = cm ? cm[j] : j;
		x0_check1(ew,X);
		}
	if (ew->x0kind & ASL_need_concom) {
		if (comb < combc)
			comeval(ew, comb, combc);
		ew->x0kind &= ~ASL_need_concom;
		}
	d0 = con_de;
	k = n_conjac[1];
	cscale = asl->i.cscale;
	c1 = asl->i.c_cexp1st_;
	kv = 0;
	vmi = 0;
	if ((vscale = asl->i.vscale))
		kv = 2;
	if (asl->i.vmap) {
		vmi = get_vminv_ASL((ASL*)asl);
		++kv;
		}
	if (!(gr0 = asl->i.Cgrad0))
		asl->i.Cgrad0 = gr0 = asl->i.Cgrad_;
	w = ew->w;
	skipped = 0;
	for(; j < k; ++j) {
		i = j;
		if (cm)
			i = cm[j];
		ew->co_index = i;
		d = d0 + i;
		ew->x0kind &= ~ASL_partials_skipped;
		if (c1 && (nc1 = c1[i+1] - c1[i]))
			com1eval(ew, c1[i], nc1);
		o = d->o.e;
		if (*o == nOPRET)
			f = w[o[1]];
		else
			f = eval1(o, ew);
		if (ew->x0kind & ASL_partials_skipped) {
			/* not evaluated for con1grd, nor for jac1val: */
			/* ASL_have_conval goes now, since an error in a */
			/* later row jumps past the end of the loop and */
			/* would leave it from an earlier call at this x */
			ew->ncxval[i] = ew->nxval - 1;
			ew->x0kind &= ~ASL_have_conval;
			skipped = 1;
			}
		else	/* as by con1ival: con1grd may reuse the row */
			ew->ncxval[i] = ew->nxval;
		if (!F)
			continue;
		gr = gr0[i];
		switch(kv) {
		  case 3:
			for(; gr; gr = gr->next) {
				j1 = vmi[gr->varno];
				f += X[j1] * vscale[j1] * gr->coef;
				}
			break;
		  case 2:
			for(; gr; gr = gr->next) {
				j1 = gr->varno;
				f += X[j1] * vscale[j1] * gr->coef;
				}
			break;
		  case 1:
			for(; gr; gr = gr->next)
				f += X[vmi[gr->varno]] * gr->coef;
			break;
		  case 0:
			for(; gr; gr = gr->next)
				f += X[gr->varno] * gr->coef;
		  }
		if (cscale)
			f *= cscale[j];
		*F++ = f;
		}
	/* ASL_have_conval is not tied to the rows of n_conjac that */
	/* set it: an error that skipped no partials leaves the bit */
	/* of an earlier call with fewer rows (older, not handled). */
	if (!skipped)	/* else cleared in the loop */
		ew->x0kind |= ASL_have_conval;
 done:
	ew->err_jmpw = Jsave;
	}

 int
lcon1val_ew_ASL(EvalWorkspace *ew, int i, const real *X, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	cde *d;
	int *c1, ij, nc1, *o;
	real f;

	asl = (ASL_fg*)ew->asl;
	Jsave = ew->err_jmpw;
	if (nerror && *nerror >= 0) {
		ew->err_jmpw = &err_jmp0;
		ij = setjmp(err_jmp0.jb);
		if ((*nerror = ij)) {
			f = 0.;
			goto done;
			}
		}
	errno = 0;	/* in case f77 set errno opening files */
	++ew->stats.lconval;
	ew->co_index = i + n_con;
	if (!(ew->x0kind & ASL_x_known))
		x0_check1(ew,X);
	if (ew->x0kind & ASL_need_concom) {
		if (comb < combc)
			comeval(ew, comb, combc);
		ew->x0kind &= ~ASL_need_concom;
		}
	if ((c1 = l_cexp1st) && (nc1 = c1[i+1] - c1[i]))
		com1eval(ew, c1[i], nc1);
	d = lcon_de + i;
	o = d->o.e;
	if (*o == nOPRET)
		f = ew->w[o[1]];
	else
		f = eval1(o, ew);
	ew->nlxval[i] = ew->nxval;
 done:
	ew->err_jmpw = Jsave;
	return f != 0.;
	}

 void
obj1grd_ew_ASL(EvalWorkspace *ew, int nobj, const real *X, real *G, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	cde *c;
	derpblock *db;
	fint ne0;
	int *dv, *dvr, i, ij, j, *vmi, *z;
	lincoef *lc, *lce;
	linpart *lp, **plp;
	ograd *gr, *gr1;
	real *s, t, *vscale, *w;
	static char who[] = "obj1grd";

	asl = (ASL_fg*)ew->asl;
	if (!want_derivs)
		No_derivs_ASL(who);
	ne0 = -1;
	Jsave = ew->err_jmpw;
	if (nerror && (ne0 = *nerror) >= 0) {
		ew->err_jmpw = &err_jmp0;
		ij = setjmp(err_jmp0.jb);
		if ((*nerror = ij))
			goto done;
		}
	errno = 0;	/* in case f77 set errno opening files */
	++ew->stats.objgrd;
	if (!(ew->x0kind & ASL_x_known)) {
		ew->co_index = -(nobj + 1);
		x0_check1(ew,X);
		}
	if ((ew->x0kind & (ASL_noderiv_x | ASL_noderiv_o)) && ew->wantderiv) {
		ew->co_index = -(nobj + 1);
		derivs_again(ew, 1);
		}
	if (!ew->noxval || ew->noxval[nobj] != ew->nxval) {
		if (!(ew->x0kind & ASL_x_known)) {
			ew->x0kind |= ASL_x_known;
			obj1val_ew_ASL(ew, nobj, X, nerror);
			ew->x0kind &= ~ASL_x_known;
			}
		else
			obj1val_ew_ASL(ew, nobj, X, nerror);
		if (ne0 >= 0 && *nerror)
			goto done;
		}
	if (ew->Derrs)
		deriv_errchk_ASL(ew, -(nobj+1), 1, 2);
	if (ew->x0kind & ASL_need_comba) {
		dv_funnel(asl, ew, asl->I.dvfb);
		ew->x0kind &= ~ASL_need_comba;
		}
	if (ew->x0kind & ASL_need_comoa) {
		dv_funnel(asl, ew, asl->I.dvfo);
		ew->x0kind &= ~ASL_need_comoa;
		}
	s = ew->derps;
	w = ew->w;
	c = &obj_de[nobj];
	if (c->afn)
		memset(s + c->af1, 0, c->afn*sizeof(real));
	if ((dvr = c->dvref)) {
		dv = dvr + *dvr;
		do s[*dv] = 0.; while(--dv > dvr);
		}
	for(gr = gr1 = Ograd[nobj]; gr; gr = gr->next)
		s[gr->varno] = gr->coef;
	if ((db = c->db))
		derpropa(db, asl->i.maxvar, s, w, 1.);
	if ((plp = c->c1lp)) {
		while((lp = *plp++)) {
			if ((t = s[lp->a])) {
				lc = lp->lc;
				lce = lc + lp->n;
				do s[lc->varno] += t*lc->coef;
					while(++lc < lce);
				}
			}
		}
	if (zerograds) {	/* sparse gradients */
		z = zerograds[nobj];
		while((i = *z++) >= 0)
			G[i] = 0;
		}
	gr = gr1;
	vmi = 0;
	if (asl->i.vmap)
		vmi = get_vminv_ASL((ASL*)asl);
	if ((vscale = asl->i.vscale)) {
		if (vmi)
			for(; gr; gr = gr->next) {
				j = vmi[i = gr->varno];
				G[j] = s[i] * vscale[j];
				}
		else
			for(; gr; gr = gr->next) {
				i = gr->varno;
				G[i] = s[i] * vscale[i];
				}
		}
	else if (vmi)
		for(; gr; gr = gr->next) {
			i = gr->varno;
			G[vmi[i]] = s[i];
			}
	else
		for(; gr; gr = gr->next) {
			i = gr->varno;
			G[i] = s[i];
			}
	if (fixed_zero(ew))
		fixed_vector_ASL(ew, G);
 done:
	ew->err_jmpw = Jsave;
	}

 void
con1grd_ew_ASL(EvalWorkspace *ew, int nc, const real *X, real *G, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	cde *c;
	cgrad *gr, *gr1;
	derpblock *db;
	int *dv, *dvr, i, i0, ij, j, *vmi;
	lincoef *lc, *lce;
	linpart *lp, **plp;
	real *s, t, *vscale, *w;
	static char who[] = "con1grd";

	asl = (ASL_fg*)ew->asl;
	if (!want_derivs)
		No_derivs_ASL(who);
	Jsave = ew->err_jmpw;
	if (nerror && *nerror >= 0) {
		ew->err_jmpw = &err_jmp0;
		ij = setjmp(err_jmp0.jb);
		if ((*nerror = ij)) {
			ew->err_jmpw = Jsave;
			return;
			}
		}
	errno = 0;	/* in case f77 set errno opening files */
	++ew->stats.conigrd;
	if (!(ew->x0kind & ASL_x_known)) {
		ew->co_index = nc;
		x0_check1(ew,X);
		}
	if ((ew->x0kind & (ASL_noderiv_x | ASL_noderiv_c)) && ew->wantderiv) {
		ew->co_index = nc;
		derivs_again(ew, 0);
		}
	if ((!ew->ncxval || ew->ncxval[nc] != ew->nxval)
	 && (!(ew->x0kind & ASL_have_conval)
	     || nc < n_conjac[0] || nc >= n_conjac[1])) {
		if (!(ew->x0kind & ASL_x_known)) {
			ew->x0kind |= ASL_x_known;
			con1ival(ew,nc,X,nerror);
			ew->x0kind &= ~ASL_x_known;
			}
		else
			con1ival(ew,nc,X,nerror);
		if (nerror && *nerror) {
			ew->err_jmpw = Jsave;
			return;
			}
		}
	if (ew->Derrs)
		deriv_errchk_ASL(ew, nc, 1, 2);
	if (ew->x0kind & ASL_need_comba) {
		dv_funnel(asl, ew, asl->I.dvfb);
		ew->x0kind &= ~ASL_need_comba;
		}
	if (ew->x0kind & ASL_need_comca) {
		dv_funnel(asl, ew, asl->I.dvfc);
		ew->x0kind &= ~ASL_need_comca;
		}
	s = ew->derps;
	w = ew->w;
	gr1 = asl->i.Cgrad0[nc];
	c = &con_de[nc];
	if (c->afn)
		memset(s + c->af1, 0, c->afn*sizeof(real));
	if ((dvr = c->dvref)) {
		dv = dvr + *dvr;
		do s[*dv] = 0.; while(--dv > dvr);
		}
	for(gr = gr1; gr; gr = gr->next)
		s[gr->varno] = gr->coef;
	if ((db = c->db))
		derpropa(db, asl->i.maxvar, s, w, 1.);
	if ((plp = c->c1lp)) {
		while((lp = *plp++)) {
			if ((t = s[lp->a])) {
				lc = lp->lc;
				lce = lc + lp->n;
				do s[lc->varno] += t*lc->coef;
					while(++lc < lce);
				}
			}
		}
	vmi = 0;
	if (asl->i.vmap)
		vmi = get_vminv_ASL((ASL*)asl);
	if ((vscale = asl->i.vscale)) {
		if (vmi)
			for(gr = gr1; gr; gr = gr->next) {
				i0 = gr->varno;
				s[i0] *= vscale[vmi[i0]];
				}
		else
			for(gr = gr1; gr; gr = gr->next) {
				i0 = gr->varno;
				s[i0] *= vscale[i0];
				}
		}
	gr = gr1;
	i0 = 0;
	switch(asl->i.congrd_mode) {
	  case 1:
		for(; gr; gr = gr->next)
			G[i0++] = s[gr->varno];
		break;
	  case 2:
		for(; gr; gr = gr->next)
			G[gr->goff] = s[gr->varno];
		break;
	  default:
		if (vmi) {
			for(; gr; gr = gr->next) {
				i = vmi[j = gr->varno];
				while(i0 < i)
					G[i0++] = 0;
				G[i] = s[j];
				i0 = i + 1;
				}
			}
		else
			for(; gr; gr = gr->next) {
				i = gr->varno;
				while(i0 < i)
					G[i0++] = 0;
				G[i] = s[i];
				i0 = i + 1;
				}
		i = n_var;
		while(i0 < i)
			G[i0++] = 0;
	  }
	if (fixed_zero(ew))
		fixed_row_ASL(ew, G, gr1, asl->i.congrd_mode);
	ew->err_jmpw = Jsave;
	}

 void
jac1val_ew_ASL(EvalWorkspace *ew, const real *X, real *G, fint *nerror)
{
	ASL_fg *asl;
	Jmp_buf err_jmp0, *Jsave;
	cde *c, *c0;
	cgrad *gr, **gr0, *gr1;
	derpblock *db;
	fint ne0;
	int *cm, *dv, *dvr, i, j, j1, k, maxvar, *vmi;
	lincoef *lc, *lce;
	linpart *lp, **plp;
	real *cscale, *s, t, *vscale, *w;
	static char who[] = "jac1val";

	asl = (ASL_fg*)ew->asl;
	maxvar = asl->i.maxvar;
	if (!want_derivs)
		No_derivs_ASL(who);
	ne0 = -1;
	Jsave = ew->err_jmpw;
	if (nerror && (ne0 = *nerror) >= 0) {
		ew->err_jmpw = &err_jmp0;
		j = setjmp(err_jmp0.jb);
		if ((*nerror = j))
			goto done;
		}
	errno = 0;	/* in case f77 set errno opening files */
	++ew->stats.jacval;
	cm = asl->i.cmap;
	j = n_conjac[0];
	ew->co_index = cm ? cm[j] : j;
	/* i: X is new.  x0_check1 comes first: it takes X and resets */
	/* x0kind, and derivs_again works at the point it leaves in w. */
	i = !(ew->x0kind & ASL_x_known) && x0_check1(ew,X);
	if ((ew->x0kind & (ASL_noderiv_x | ASL_noderiv_c)) && ew->wantderiv)
		derivs_again(ew, 0);
	if (i || !(ew->x0kind & ASL_have_conval)) {
		if (!(ew->x0kind & ASL_x_known)) {
			ew->x0kind |= ASL_x_known;
			con1val_ew_ASL(ew, X, 0, nerror);
			ew->x0kind &= ~ASL_x_known;
			}
		else
			con1val_ew_ASL(ew, X, 0, nerror);
		if (ne0 >= 0 && *nerror)
			goto done;
		}
	k = n_conjac[1];
	if (ew->Derrs)
		deriv_errchk_ASL(ew, j, k-j, 2);
	if (asl->i.zap_J)
		memset(G, 0, asl->i.zap_J);
	s = ew->derps;
	w = ew->w;
	c0 = con_de;
	cscale = asl->i.cscale;
	vscale = asl->i.vscale;
	vmi = 0;
	if (asl->i.vmap)
		vmi = get_vminv_ASL((ASL*)asl);
	if (ew->x0kind & ASL_need_comba) {
		dv_funnel(asl, ew, asl->I.dvfb);
		ew->x0kind &= ~ASL_need_comba;
		}
	if (ew->x0kind & ASL_need_comca) {
		dv_funnel(asl, ew, asl->I.dvfc);
		ew->x0kind &= ~ASL_need_comca;
		}
	gr0 = asl->i.Cgrad0;
	for(; j < k; ++j) {
		j1 = j;
		if (cm)
			j1 = cm[j];
		c = &c0[j1];
		if (c->afn)
			memset(s + c->af1, 0, c->afn*sizeof(real));
		if ((dvr = c->dvref)) {
			dv = dvr + *dvr;
			do s[*dv] = 0.; while(--dv > dvr);
			}
		for(gr = gr1 = gr0[j1]; gr; gr = gr->next)
			s[gr->varno] = gr->coef;
		if ((db = c->db))
			derpropa(db, maxvar, s, w, 1.);
		if ((plp = c->c1lp)) {
			while((lp = *plp++)) {
				if ((t = s[lp->a])) {
					lc = lp->lc;
					lce = lc + lp->n;
					do s[lc->varno] += t*lc->coef;
						while(++lc < lce);
					}
				}
			}
		if (vscale) {
			gr = gr1;
			if (vmi)
				for(; gr; gr = gr->next) {
					i = gr->varno;
					s[i] *= vscale[vmi[i]];
					}
			else
				for(; gr; gr = gr->next) {
					i = gr->varno;
					s[i] *= vscale[i];
					}
			}
		gr = gr1;
		if (cscale)
			for(t = cscale[j]; gr; gr = gr->next)
				G[gr->goff] = t*s[gr->varno];
		else
			for(; gr; gr = gr->next)
				G[gr->goff] = s[gr->varno];
		if (fixed_zero(ew))
			fixed_row_ASL(ew, G, gr1, 2);
		}
 done:
	ew->err_jmpw = Jsave;
	}

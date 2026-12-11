#!/usr/bin/env python3
"""Expected nldump output, read from text .nl files without the ASL.

  gen_dumps.py [AMPL]   write read/dump/<fixture>[.x<N>][.own].dump

For every text fixture listed in DUMPS: the sizes of the header, bounds
of variables and constraints, starting values, complementarity, objective
senses and constants, the linear Jacobian and objective coefficients, in
the format of test/nldump.c.  The meaning of each item follows the NL
format ("Writing .nl Files") and "Hooking Your Solver to AMPL":

- complementarity ("r" segment, "5 k j"): bounds 0 or infinite by the
  bits of k; a linear row whose body is only a constant c has c moved to
  its finite bounds (the readers' default, without
  ASL_no_linear_cc_rhs_adjust);
- want_xpi0 (N, default 3): bit 1 keeps the "x" segment in X0, bit 2 the
  "d" segment in pi0, bit 4 adds havex0 / havepi0; arrays only when the
  segment is present.  With caller arrays (".own") X0 and pi0 always
  exist, filled from the segments, and no have arrays are allocated;
- objconst(k): the objective's expression if it is a single constant.
- the starting values of read/nl/*__tokens.nl: the values TOKENS of
  gen_variants.py gives for their spellings (what the readers do today).

With AMPL given, the bounds, starting values and senses of the fixtures
that have a model are also compared with AMPL's own listing (the _svar,
_scon and _sobj suffixes), so the reading of the file is checked against
the writer.  Needs only the Python standard library.
"""
import math
import os
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from gen_variants import TOKENS

HERE = os.path.dirname(os.path.abspath(__file__))
TEST = os.path.dirname(HERE)
INF = math.inf
# the values the readers take from the spellings of read/nl/*__tokens.nl
TOKEN_VALUE = dict(TOKENS)
# (area, fixture, want_xpi0 values, also with caller arrays)
DUMPS = [('feat', f, (3,), False) for f in (
    'feat_compl', 'feat_int', 'feat_lp', 'feat_net', 'feat_objrep',
    'feat_objrep_eq', 'feat_objs', 'feat_qp', 'feat_qpnl1', 'feat_qpnl2',
    'feat_rows')]
DUMPS += [('svc', f, (3,), False) for f in ('svc_lin', 'svc_sos', 'svc_suf')]
DUMPS += [('ops', f, (3,), False) for f in (
    'cmb_chain1', 'cmb_chain7', 'cmb_nary', 'cmb_nonsmooth')]
DUMPS += [('read', f[:-3], (3,), False) for f in sorted(os.listdir(
    os.path.join(TEST, 'read', 'nl'))) if f.endswith('.nl')
    and f != 'feat_rows__duals.nl'
    # letters after the numbers: read here as numbers only
    and not f.endswith('__junk.nl')]
DUMPS += [('read', 'feat_rows__duals', range(8), True)]
# Reader flags that change the dump (read/flags.txt):
#   zerodropJ, zerodropG, zerodropGJ  ASL_J_zerodrop, ASL_G_zerodrop,
#             ASL_GJ_zerodrop (pfgh_read): zero linear coefficients of rows,
#             of objectives, of both left out
#   noadjust  ASL_no_linear_cc_rhs_adjust: complementarity bounds as read
FLAG_DUMPS = [('feat', 'feat_objs', 'zerodropJ'),
              ('feat', 'feat_objs', 'zerodropG'),
              ('feat', 'feat_rows', 'zerodropG'),
              ('feat', 'feat_objs', 'zerodropGJ'),
              ('feat', 'feat_rows', 'zerodropJ'),
              ('feat', 'feat_rows', 'zerodropGJ'),
              ('feat', 'feat_compl', 'noadjust')]


def num(x):
    if x == INF:
        return 'Infinity'
    if x == -INF:
        return '-Infinity'
    return '%.17g' % x


def read_nl(path):
    """The items nldump prints, from a text .nl file."""
    with open(path) as f:
        lines = [l.split('#')[0].split() for l in f.read().splitlines()]
    h = [list(map(int, l)) for l in lines[1:10]]
    opts = lines[0][0][1:].split() + lines[0][1:]
    k = int(opts[0]) if opts and opts[0] else 0
    nl = {'options': [k] + [int(x) for x in opts[1:k + 1]],
          'vbtol': float(opts[k + 1]) if k >= 2 and int(opts[2]) == 3
          else None,
          'n_var': h[0][0], 'n_con': h[0][1], 'n_obj': h[0][2], 'hdr': h,
          'x': {}, 'd': {}, 'J': [], 'G': [], 'cvar': {}, 'objtype': {},
          'objexpr': {}, 'LUv': None, 'LUrhs': None}
    k = 10
    while k < len(lines):
        t = lines[k]
        k += 1
        if not t:
            continue
        seg, arg = t[0][0], t[0][1:]
        if seg in 'br' and not arg:
            k = bounds(nl, seg, lines, k)
        elif seg in 'xd':
            n = int(t[1]) if len(t) > 1 else int(arg)
            for l in lines[k:k + n]:
                nl[seg][int(l[0])] = (TOKEN_VALUE[l[1]] if l[1] in TOKEN_VALUE
                                      else float(l[1]))
            k += n
        elif seg in 'JG':
            i, n = int(arg), int(t[1])
            for l in lines[k:k + n]:
                nl[seg].append((i, int(l[0]), float(l[1])))
            k += n
        elif seg == 'O':
            nl['objtype'][int(arg)] = int(t[1])
            nl['objexpr'][int(arg)] = objexpr(lines, k)
    return nl


def objexpr(lines, k):
    """The constant of an objective whose expression is one constant."""
    t = lines[k]
    nxt = lines[k + 1] if k + 1 < len(lines) else []
    if t[0].startswith('n') and (not nxt or not nxt[0][0] in 'onvfh'):
        return float(t[0][1:])
    return 0.0


def bounds(nl, seg, lines, k):
    n = nl['n_var'] if seg == 'b' else nl['n_con']
    lu = []
    for i, t in enumerate(lines[k:k + n]):
        kind = int(t[0])
        v = [float(x) for x in t[1:]]
        if kind == 0:
            lu.append((v[0], v[1]))
        elif kind == 1:
            lu.append((-INF, v[0]))
        elif kind == 2:
            lu.append((v[0], INF))
        elif kind == 3:
            lu.append((-INF, INF))
        elif kind == 4:
            lu.append((v[0], v[0]))
        else:	# complementarity "5 k j"
            bits, j = int(t[1]), int(t[2])
            nl['cvar'][i] = j
            lu.append((-INF if bits & 2 else 0.0, INF if bits & 1 else 0.0))
    nl['LUv' if seg == 'b' else 'LUrhs'] = lu
    return k + n


def cc_adjust(nl, constants):
    """Move the constant body c of a linear complementarity row to its
    finite bounds."""
    nlc = nl['hdr'][1][0]
    for i, c in constants.items():
        if i in nl['cvar'] and i >= nlc:
            lo, up = nl['LUrhs'][i]
            nl['LUrhs'][i] = (lo - c if lo != -INF else lo,
                              up - c if up != INF else up)


def con_constants(path):
    """Constraint bodies that are a single constant: {row: value}."""
    with open(path) as f:
        lines = [l.split('#')[0].split() for l in f.read().splitlines()]
    out = {}
    for k, t in enumerate(lines):
        if t and t[0].startswith('C') and t[0][1:].isdigit():
            nxt = lines[k + 2] if k + 2 < len(lines) else []
            e = lines[k + 1]
            if e[0].startswith('n') and (not nxt or nxt[0][0] not in 'onvfh'):
                out[int(t[0][1:])] = float(e[0][1:])
    return out


def sizes(nl):
    h = nl['hdr']
    opt = 'options ' + ' '.join(map(str, nl['options']))
    if nl['vbtol'] is not None:
        opt += ' vbtol ' + num(nl['vbtol'])
    n_cc = h[1][2] if len(h[1]) > 2 else 0
    nlvb = h[3][2] if len(h[3]) > 2 else -1
    return [opt, 'sizes %d %d %d %d %d %d' % (h[0][0], h[0][1], h[0][2], h[0][3],
                                          h[0][4], h[0][5] if len(h[0]) > 5
                                          else 0),
            'sizes nl %d %d %d %d %d %d %d %d' % (
                h[1][0], h[1][1], nlvb, h[3][0], h[3][1], h[5][2], h[5][3],
                h[5][4]),
            'sizes int %d %d %d nz %d %d cc %d' % (h[4][0], h[5][0], h[5][1],
                                                   h[6][0], h[6][1], n_cc)]


def start(values, present, n, want, have_bit, own):
    """Per index: (value text, have text) or ('-', '')."""
    keep = own or (want and present)
    have = not own and want and have_bit and present
    out = []
    for i in range(n):
        v = num(values.get(i, 0.0)) if keep else '-'
        out.append(' ' + v + (' %d' % (i in values) if have else ''))
    return out


def dump(nl, xpi0, own, drop=''):
    out = sizes(nl)
    xs = start(nl['x'], bool(nl['x']), nl['n_var'], xpi0 & 1, xpi0 & 4, own)
    for j, (lo, up) in enumerate(nl['LUv']):
        out.append('v %d %s %s%s' % (j, num(lo), num(up), xs[j]))
    ds = start(nl['d'], bool(nl['d']), nl['n_con'], xpi0 & 2, xpi0 & 4, own)
    for i, (lo, up) in enumerate(nl['LUrhs'] or []):
        out.append('c %d %s %s%s' % (i, num(lo), num(up), ds[i]))
    for i in sorted(nl['cvar']):
        out.append('cc %d %d' % (i, nl['cvar'][i]))
    for k in range(nl['n_obj']):
        out.append('o %d %d %s' % (k, nl['objtype'][k],
                                   num(nl['objexpr'][k])))
    for seg in 'JG':
        for i, j, a in sorted(nl[seg]):
            if a == 0 and seg in drop:
                continue
            out.append('%s %d %d %s' % (seg, i, j, num(a)))
    return '\n'.join(out) + '\n'


AMPL_LIST = r'''option presolve 0%s, auxfiles '';
model '%s';
write 'g%s';
for {j in 1.._snvars} printf "v %%d %%.17g %%.17g %%.17g %%s\n", j-1,
    _svar[j].lb, _svar[j].ub, _svar[j].val, _svarname[j];
for {i in 1.._sncons} printf "c %%d %%.17g %%.17g %%s\n", i-1,
    _scon[i].lb, _scon[i].ub, _sconname[i];
for {o_ in 1.._snobjs} printf "o %%d %%d\n", o_-1,
    if _sobj[o_].sense = 'maximize' then 1 else 0;
'''


def ampl_check(ampl, area, fixture, nl):
    """Bounds, starting values and senses of nl against AMPL's listing."""
    mod = os.path.join(TEST, area, 'models', fixture + '.mod')
    if not os.path.exists(mod):
        return 0
    # as gen_fixtures.py writes them: svc keeps AMPL's linearization
    opt = '' if area == 'svc' else ', pl_linearize 0'
    with tempfile.TemporaryDirectory() as tmp:
        # written first: the linearization adds variables and rows
        stub = os.path.join(tmp, fixture)
        r = subprocess.run([ampl, '-'], input=AMPL_LIST % (opt, mod, stub),
                           text=True, capture_output=True)
    got, skip = [], set()
    for l in r.stdout.split('\n'):
        t = l.split()
        if not t or t[0] not in ('v', 'c', 'o'):
            continue
        key = (t[0], int(t[1]))
        # AMPL's listing does not show the bounds it writes for the rows
        # and columns of its linearization (names with "@"), nor
        # complementarity rows; those are not compared.
        if t[0] != 'o' and ('@' in t[-1] or t[0] == 'c'
                            and key[1] in nl['cvar']):
            skip.add(key)
            continue
        if t[0] != 'o':
            t = t[:2] + [num(float(x.replace('Infinity', 'inf')))
                         for x in t[2:-1]]
        got.append(' '.join(t))
    mine = ['v %d %s %s %s' % (j, num(lo), num(up), num(nl['x'].get(j, 0.0)))
            for j, (lo, up) in enumerate(nl['LUv']) if ('v', j) not in skip]
    mine += ['c %d %s %s' % (i, num(lo), num(up))
             for i, (lo, up) in enumerate(nl['LUrhs'] or [])
             if ('c', i) not in skip]
    mine += ['o %d %d' % (k, nl['objtype'][k]) for k in range(nl['n_obj'])]
    if got != mine:
        print('%s: AMPL listing differs from the file' % fixture)
        if len(got) != len(mine):
            print('  %d lines from AMPL, %d from the file' % (len(got),
                                                             len(mine)))
            print(r.stdout[-300:], r.stderr)
        for a, b in zip(got, mine):
            if a != b:
                print('  AMPL %s | file %s' % (a, b))
        return 1
    return 0


def main(ampl):
    outdir = os.path.join(TEST, 'read', 'dump')
    os.makedirs(outdir, exist_ok=True)
    bad = 0
    for area, fixture, xpi0s, own in DUMPS:
        path = os.path.join(TEST, area, 'nl', fixture + '.nl')
        nl = read_nl(path)
        cc_adjust(nl, con_constants(path))
        if ampl:
            bad += ampl_check(ampl, area, fixture, nl)
        for x in xpi0s:
            for o in (False, True) if own else (False,):
                name = fixture + ('' if x == 3 and not own else '.x%d' % x)
                name += '.own' if o else ''
                with open(os.path.join(outdir, name + '.dump'), 'w') as f:
                    f.write(dump(nl, x, o))
    for area, fixture, flag in FLAG_DUMPS:
        path = os.path.join(TEST, area, 'nl', fixture + '.nl')
        nl = read_nl(path)
        if flag != 'noadjust':
            cc_adjust(nl, con_constants(path))
        drop = {'zerodropJ': 'J', 'zerodropG': 'G',
                'zerodropGJ': 'GJ'}.get(flag, '')
        with open(os.path.join(outdir, '%s.%s.dump' % (fixture, flag)),
                  'w') as f:
            f.write(dump(nl, 3, False, drop))
    return bad


if __name__ == '__main__':
    if len(sys.argv) > 2:
        sys.exit(__doc__)
    sys.exit(1 if main(sys.argv[1] if len(sys.argv) > 1 else None) else 0)

#!/usr/bin/env python3
"""Fixtures of the call-sequence checks: feat/func and svc/drv.

  gen_calls.py models      write the shifted copies feat/func/models/*_s?.mod
  gen_calls.py nl AMPL     write, with AMPL, for every model of
        feat/func/models:  nl/<name>.nl (text), nlb/<name>.nl (binary),
        and for a model whose functions all have an equivalent expression
        (EQUIVALENT) nl/<name>__eq.nl and nl/<name>.exp;
        svc/drv/models:    nl/<name>.nl with .row and .col, nl/<name>.exp
        (no .exp for drv_err*: errors at the start point)

feat/func holds models with imported functions.  AMPL writes the calls
without knowing the functions (it cannot evaluate them); the checker
svc/funccheck.c registers them itself.  "<name>__eq.nl" is the same
model with every call replaced by the expression the function computes:
the checker compares values and derivatives of the two files.
"<name>.exp" holds AMPL's values of that model at the start point, in
the format of gen_fixtures.py.  The AMPL version goes to
<area>/ampl_version.txt.  Needs only the Python standard library.
"""
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True   # no __pycache__ beside the sources
import gen_fixtures as gf

FUNC = os.path.join(gf.TEST, 'feat', 'func')
DRV = os.path.join(gf.TEST, 'svc', 'drv')

# What the functions of svc/funccheck.c compute.  sel takes the name of
# the expression as its first argument.
EQUIVALENT = {
    'xexpy': lambda a: '(({0})*exp({1}))'.format(*a),
    'quad3': lambda a: '(({0})*({1}) + ({1})*({2})^2)'.format(*a),
    'sel': lambda a: '(({0})^{1})'.format(
        a[1], {"'sq'": 2, "'cube'": 3}[a[0]]),
}

SHIFTED = {'func_basic': ('s1', 's2'), 'func_two': ('s2',)}


def write_shifted():
    """Shifted copies as those of ops (gen_fixtures.py, SHIFTS): they
    move the calls in the expression array of the solvers2 pfgh reader,
    which stores a call in two forms."""
    for base, suffixes in SHIFTED.items():
        with open(os.path.join(FUNC, 'models', base + '.mod')) as f:
            text = f.read()
        head, rest = text.split('\n\n', 1)
        decl, rest = rest.split('\n\n', 1)
        for suffix in suffixes:
            terms = gf.SHIFTS[suffix]
            note = gf.SHIFT_NOTE.format(base=base, terms=terms).replace(
                'gen_fixtures.py', 'gen_calls.py')
            body = gf.BODY_HEAD.sub(r'\1 %s +\n    ' % terms, rest)
            path = os.path.join(FUNC, 'models', '%s_%s.mod' % (base, suffix))
            with open(path, 'w', newline='\n') as f:
                f.write('\n\n'.join((head, decl, note.rstrip('\n'), body)))


def declared(text):
    return re.findall(r'(?m)^function (\w+);', text)


def equivalent(text):
    """The model with every call of an imported function replaced by
    its expression, innermost calls last."""
    text = re.sub(r'(?m)^function \w+;\n', '', text)
    while True:
        m = re.search(r'\b(%s)\(' % '|'.join(EQUIVALENT), text)
        if not m:
            return text
        end = gf.call_end(text, m.end() - 1)
        args = gf.split_args(text[m.end():end - 1])
        text = text[:m.start()] + EQUIVALENT[m.group(1)](args) + text[end:]


def nl_func(ampl, mod, name):
    files = {'nl': os.path.join(FUNC, 'nl', name),
             'nlb': os.path.join(FUNC, 'nlb', name),
             'exp': os.path.join(FUNC, 'nl', name + '.exp')}
    err = gf.run_ampl(ampl, (gf.RUN_MODEL + gf.RUN_WRITE).format(
        mod=mod, **files))
    with open(mod) as f:
        text = f.read()
    if err or not set(declared(text)) <= set(EQUIVALENT):
        return err
    eq = os.path.join(FUNC, 'nl', name + '__eq')
    if os.path.exists(files['exp']):
        os.remove(files['exp'])
    with open(eq + '.mod', 'w') as f:
        f.write(equivalent(text))
    run = gf.RUN_MODEL + "write 'g{nl}';\n" + gf.RUN_EXP
    err = gf.run_ampl(ampl, run.format(mod=eq + '.mod', nl=eq,
                                       exp=files['exp']))
    os.remove(eq + '.mod')
    return err


RUN_DRV = """\
option presolve 0, pl_linearize 0, auxfiles rc;
model '{mod}';
write 'g{nl}';
""" + gf.RUN_EXP


def nl_drv(ampl, mod, name):
    """The drv_err* models cannot be evaluated at their start point:
    they get no .exp file."""
    nl = os.path.join(DRV, 'nl', name)
    if os.path.exists(nl + '.exp'):
        os.remove(nl + '.exp')
    run = RUN_DRV
    if name.startswith('drv_err'):
        run = run[:-len(gf.RUN_EXP)]
    return gf.run_ampl(ampl, run.format(mod=mod, nl=nl, exp=nl + '.exp'))


def record_version(ampl, area):
    r = subprocess.run([ampl, '-v'], input='', text=True,
                       capture_output=True)
    m = re.search(r'AMPL Version (\d+)', r.stdout + r.stderr)
    with open(os.path.join(area, 'ampl_version.txt'), 'w',
              newline='\n') as f:
        f.write('# Written by gen_calls.py: the version of AMPL that '
                'wrote the fixtures\n# of this directory.\n%s\n'
                % (m.group(1) if m else 'unknown'))


def nl(ampl):
    bad = 0
    for area, one in ((FUNC, nl_func), (DRV, nl_drv)):
        mdir = os.path.join(area, 'models')
        for mod in sorted(os.listdir(mdir)):
            if not mod.endswith('.mod'):
                continue
            err = one(ampl, os.path.join(mdir, mod), mod[:-4])
            if err:
                bad += 1
                print('%s: %s' % (mod, err))
        record_version(ampl, area)
    return bad


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'models':
        write_shifted()
    elif len(sys.argv) > 2 and sys.argv[1] == 'nl':
        sys.exit(1 if nl(sys.argv[2]) else 0)
    else:
        sys.exit(__doc__)

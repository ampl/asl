#!/usr/bin/env python3
"""Check that the shifted copies of ops/ (<base>_s1, <base>_s2) meet the
other stored form of their operations in the solvers2 readers.

  align_forms.py BUILD [CC]

BUILD  a build directory of this repository with the solvers2 library
       (BUILD/lib/libasl2.a and the generated BUILD/include/arith.h)
CC     the C compiler (default: cc)

The solvers2 readers store an operation that carries pointers in one of
two forms ("...align" opcodes, src/solvers2/opno2.h), depending on the
position where it starts (isodd/opalign in fg_read.c, needalign in
pfghread.c).  This script compiles copies of those two files that print
every such decision ("ALIGN <reader> <line> <0|1>"), links them with
derivcheck, reads every shifted family of ops/nl with fg_read and
pfgh_read, and compares, site by site and occurrence by occurrence in
reading order, the forms of each copy with those of its base fixture.

A family must have decisions in its base fixture. For each reader that
has decisions there, at least one copy must store an occurrence in the other
form (a copy may serve one reader only: _s1 moves fg_read, _s2
pfgh_read).  Sites that no copy moves are listed: their position is fixed
by the code before them (for example an operation that starts a new
block), so a shift in the model cannot reach their other form.
Exit status 1 if a family fails.  Temporary files only; the result
depends on the platform (pointer size), so run it where the fixtures are
meant to be checked.  Needs only the Python standard library.
"""
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
TEST = os.path.dirname(HERE)
SRC = os.path.join(os.path.dirname(TEST), 'src', 'solvers2')
OPS = os.path.join(TEST, 'ops', 'nl')
LOG = ('static int align_log(int line, int r){fprintf(stderr,'
       '"ALIGN %s %%d %%d\\n",line,r!=0);return r;}\n')
ODD = '(((size_t)&op[n]) & (sizeof(void*)-1))'
# (file, reader, [(definition, replacement)])
PATCHES = (
    ('fg_read.c', 'fg', [
        ('#define isodd(op,n) %s\n' % ODD,
         '#define isodd(op,n) align_log(__LINE__,(int)%s)\n' % ODD),
        ('#define opalign(op,n,a) if %s *op++ = a;\n' % ODD,
         '#define opalign(op,n,a) if (align_log(__LINE__,(int)%s)) '
         '*op++ = a;\n' % ODD)]),
    ('pfghread.c', 'pfgh', [
        ('#define needalign(op,n) ((size_t)&op[n]) & (sizeof(void*)-1)\n',
         '#define needalign(op,n) align_log(__LINE__,(int)%s)\n' % ODD)]),
)


SOURCE = {}	# reader: lines of its instrumented source


def site(key):
    """reader:line and the opcode set there (the first "...align" name in
    the lines after the decision)."""
    reader, line = key
    for text in SOURCE[reader][line - 1:line + 8]:
        names = [n for n in re.findall(r'\b(\w+align)\b', text)
                 if n not in ('opalign', 'needalign')]
        if names:
            return '%s:%d(%s)' % (reader, line, names[0])
    return '%s:%d' % key


def build(build, cc, tmp):
    """The instrumented derivcheck; returns its path."""
    flags = ['-O1', '-DNo_Control87', '-I' + os.path.join(build, 'include'),
             '-I' + SRC, '-w']
    objs = []
    for name, reader, subs in PATCHES:
        with open(os.path.join(SRC, name)) as f:
            text = f.read()
        for old, new in subs:
            if text.count(old) != 1:
                sys.exit('%s: the definition to instrument changed: %s'
                         % (name, old.strip()))
            text = text.replace(old, (LOG % reader if new is subs[0][1]
                                      else '') + new)
        SOURCE[reader] = text.split('\n')
        src = os.path.join(tmp, name)
        with open(src, 'w') as f:
            f.write(text)
        objs.append(src[:-2] + '.o')
        subprocess.check_call([cc, '-c', '-o', objs[-1], src] + flags)
    exe = os.path.join(tmp, 'dc2')
    subprocess.check_call([cc, '-o', exe, '-DDERIVCHECK_ASL2',
                           os.path.join(TEST, 'derivcheck.c')] + flags + objs
                          + [os.path.join(build, 'lib', 'libasl2.a'), '-lm'])
    return exe


def decisions(exe, stub):
    """{(reader, line): [form of each occurrence, in reading order]}"""
    out = defaultdict(list)
    for reader in ('fg', 'pfgh'):
        r = subprocess.run([exe, stub, reader, '0', 'r'], capture_output=True,
                           text=True, timeout=120)
        if r.returncode not in (0, 3):
            sys.exit('%s %s: derivcheck exit %d\n%s%s' %
                     (stub, reader, r.returncode, r.stdout, r.stderr))
        for line in r.stderr.split('\n'):
            t = line.split()
            if len(t) == 4 and t[0] == 'ALIGN':
                out[(t[1], int(t[2]))].append(int(t[3]))
    return out


def family(exe, base):
    """Prints the flips of the copies of base; returns 0 if it passes."""
    b = decisions(exe, os.path.join(OPS, base))
    if not b:
        print('%-22s FAIL: no alignment decisions' % base)
        return 1
    moved = set()
    for suffix in ('_s1', '_s2'):
        c = decisions(exe, os.path.join(OPS, base + suffix))
        parts = []
        for key in sorted(set(b) | set(c)):
            x, y = b.get(key, []), c.get(key, [])
            n = sum(1 for p, q in zip(x, y) if p != q)
            if n:
                moved.add(key)
            parts.append('%s %d/%d' % (site(key), n, len(x)))
        print('%-22s moved (reader:line moved/occurrences): %s'
              % (base + suffix, ', '.join(parts)))
    fail = [r for r in ('fg', 'pfgh')
            if any(k[0] == r for k in b) and not any(k[0] == r for k in moved)]
    fixed = [site(k) for k in sorted(b) if k not in moved]
    print('%-22s %s; never moved: %s' % (
        base, 'FAIL: no copy moves ' + ' '.join(fail) if fail else 'ok',
        ' '.join(fixed) or '-'))
    return 1 if fail else 0


def main(argv):
    if len(argv) not in (2, 3):
        sys.exit(__doc__)
    cc = argv[2] if len(argv) > 2 else os.environ.get('CC', 'cc')
    bases = sorted(f[:-6] for f in os.listdir(OPS) if f.endswith('_s1.nl'))
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(os.path.abspath(argv[1]), cc, tmp)
        bad = sum(family(exe, base) for base in bases)
    print('%d shifted families, %d failed' % (len(bases), bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))

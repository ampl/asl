#!/usr/bin/env python3
"""Variants of .nl files for test/read.

  gen_variants.py AMPL     write read/nl/<base>__<variant>.nl (files a
                           reader must treat like the base file) and
                           read/bad/<base>__<variant>.nl (damaged files
                           a reader must reject without crashing)

The base files are AMPL-written fixtures of test/feat and test/ops.
Accepted variants:
  comments  written by AMPL with "option nl_comments 1": a comment on
            every line
  crlf      CR LF line ends
  blanks    blanks and tabs at the ends of lines
  digits    every real number written with 17 digits and an exponent
            ("%.16e"), the integers left alone
  opts0     first line "g": no options
  vbtol     first line with four options, the second 3, and a vbtol
  long      the optional counts written as zeros: logical constraints
            (line 2), complementarity (line 3)
  order     the segments of bounds, starting values and objective
            gradients moved before the expressions
  duals     (feat_rows) a "d" segment of dual starting values added at
            the end, one of them an explicit zero
  junk      (feat_rows) letters right after the numbers of the constants
            ("n2abc") and of the starting values: a number ends where its
            text ends, and the rest of the line is ignored like a comment
  tokens    (feat_rows) the starting values written as TOKENS: number-like
            spellings that are not NL numbers; its dump (gen_dumps.py)
            pins what the readers make of them today, which is not a
            documented requirement
  inf       the bounds of variables and constraints all written as
            ranges, with "Infinity", "-Infinity" and numbers that
            overflow ("1e400", "-1e400") for the missing sides
Damaged files:
  trunc50, trunc90   the first 50 % / 90 % of the lines
  count     one more constraint in the header than the file holds
  index     a variable index beyond the last one in a J segment
  opcode    an unknown operator (o999)
  segment   a line with an unknown segment letter
  comneg    a negative count of common expressions (line 10 of the
            header; found by mutation)
  emptyj    the linear part of one constraint removed (header and column
            counts adjusted, so the file is consistent) and written as
            an empty segment "J<i> 0": the readers want no segment for
            an empty row, and reject this one
  nvar0     no variables in the header
Name files for test/svc/names (svc/namecheck.c), from svc/nl/svc_suf:
  crlf/     .row and .col with CR LF line ends
  long/     .col with a name of 600 characters (the readers' line buffer
            holds 512)
  plain.names, long.names   the expected listings: plain.names for the
            unchanged files and for crlf/
Needs only the Python standard library (and AMPL for "comments").
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TEST = os.path.dirname(HERE)
BASES = (('feat', 'feat_rows'), ('feat', 'feat_qp'), ('feat', 'feat_int'),
         ('ops', 'op_pow'))
REAL = re.compile(r'^-?(\d+\.\d*|\.\d+|\d+)([eE][-+]?\d+)?$')


def lines_of(area, base):
    with open(os.path.join(TEST, area, 'nl', base + '.nl')) as f:
        return f.read().split('\n')


def write(sub, name, text):
    path = os.path.join(TEST, 'read', sub, name + '.nl')
    with open(path, 'w', newline='') as f:
        f.write(text)


def real_token(tok):
    """A token to rewrite in "digits": a number with a point or an
    exponent, alone or after the "n" of a constant."""
    lead = 'n' if tok.startswith('n') else ''
    body = tok[len(lead):]
    if not REAL.match(body) or not re.search(r'[.eE]', body):
        return tok
    return lead + '%.16e' % float(body)


def digits(lines):
    out = lines[:header_lines(lines)]
    for line in lines[len(out):]:
        code, sep, comment = line.partition('#')
        if not code or code[0].isalpha() and code[0] != 'n':
            out.append(line)	# segment lines, operators, variables
            continue
        toks = [real_token(t) for t in code.split()]
        out.append(' '.join(toks) + (sep + comment if sep else ''))
    return out


def header_lines(lines):
    return 10	# AMPL's text header: "g..." and nine lines of counts


def long_counts(lines):
    out = lines[:]
    for i, width in ((1, 6), (2, 6)):
        code, sep, comment = out[i].partition('#')
        toks = code.split()
        toks += ['0'] * (width - len(toks))
        out[i] = ' ' + ' '.join(toks) + ('\t' + sep + comment if sep else '')
    return out


SEGMENT = re.compile(r'^([FSVCOLbrxdkJG])(\d|\s|$)')


def reorder(lines):
    """b, r, x, d first, then the other segments in their order, with the
    G segments before the k segment (k must precede J)."""
    head, segs = lines[:header_lines(lines)], []
    for line in lines[len(head):]:
        if not line:
            continue	# the file's final newline, restored below
        m = SEGMENT.match(line)
        if m or not segs:
            segs.append((m.group(1) if m else '', [line]))
        else:
            segs[-1][1].append(line)
    first = [s for s in segs if s[0] in 'brxd' and s[0]]
    grad = [s for s in segs if s[0] == 'G']
    rest = [s for s in segs if s not in first and s not in grad]
    k = next(i for i, s in enumerate(rest) if s[0] == 'k')
    order = first + rest[:k] + grad + rest[k:]
    return head + [l for _, ls in order for l in ls] + ['']


def junk(lines):
    """Letters after the numbers of constants and starting values."""
    out, left = [], 0
    for line in lines:
        if left:
            left -= 1
            line += 'xyz'
        elif re.match(r'^n-?[\d.]', line):
            line += 'abc'
        elif re.match(r'^x\d', line):
            left = int(line[1:].split()[0])
        out.append(line)
    return out


# Spellings of the starting values in "tokens", one per variable, and the
# value the readers take from each (gen_dumps.py writes the dump with
# these): a hexadecimal number is read whole; a Fortran exponent ("d"), a
# decimal comma, a bare "e" and trailing letters end the number.
TOKENS = (('0x10', 16.0), ('1d2', 1.0), ('1,9', 1.0), ('3e', 3.0),
          ('+1.1', 1.1), ('.5e1x', 5.0))


def tokens(lines):
    """The x segment's values replaced by the spellings of TOKENS."""
    out = lines[:]
    k = next(i for i, l in enumerate(lines) if re.match(r'^x\d', l))
    n = int(lines[k][1:].split()[0])
    assert n == len(TOKENS), 'one token per starting value'
    for i, (tok, _) in enumerate(TOKENS):
        out[k + 1 + i] = '%s %s' % (lines[k + 1 + i].split()[0], tok)
    return out


def infinite(lines):
    """Every bound of the b and r segments as a range (kind 0)."""
    out, seg = [], False
    for line in lines:
        w = line.split()
        if line in ('b', 'r'):
            seg = True
        elif seg and w and w[0] == '3':
            line = '0 -Infinity Infinity'
        elif seg and w and w[0] == '2':
            line = '0 %s 1e400' % w[1]
        elif seg and w and w[0] == '1':
            line = '0 -1e400 %s' % w[1]
        elif seg and not (w and w[0] in '045'):
            seg = False
        out.append(line)
    return out


def empty_row(lines):
    """The first J segment emptied: "J<i> 0", with the header's count of
    Jacobian nonzeros and the column counts (k segment) adjusted."""
    j = next(i for i, l in enumerate(lines) if l.startswith('J'))
    n = int(lines[j].split()[1])
    gone = [int(l.split()[0]) for l in lines[j + 1:j + 1 + n]]
    out = lines[:j] + [lines[j].split()[0] + ' 0'] + lines[j + 1 + n:]
    code, sep, comment = out[7].partition('#')
    counts = code.split()
    counts[0] = str(int(counts[0]) - n)
    out[7] = ' ' + ' '.join(counts) + '\t' + sep + comment
    k = next(i for i, l in enumerate(out) if re.match(r'^k\d', l))
    for col in range(int(out[k][1:].split()[0])):
        # cumulative count of the columns 0..col
        out[k + 1 + col] = str(int(out[k + 1 + col])
                               - sum(1 for g in gone if g <= col))
    return out


def accepted(area, base, ampl):
    lines = lines_of(area, base)
    write('nl', base + '__crlf', '\r\n'.join(lines))
    write('nl', base + '__blanks', '\n'.join(
        l + (' \t ' if l else '') for l in lines))
    write('nl', base + '__digits', '\n'.join(digits(lines)))
    write('nl', base + '__opts0', '\n'.join(['g'] + lines[1:]))
    write('nl', base + '__vbtol', '\n'.join(['g4 0 3 0 0 2.5e-07']
                                             + lines[1:]))
    write('nl', base + '__long', '\n'.join(long_counts(lines)))
    write('nl', base + '__order', '\n'.join(reorder(lines)))
    write('nl', base + '__inf', '\n'.join(infinite(lines)))
    if base == 'feat_rows':
        write('nl', base + '__junk', '\n'.join(junk(lines)))
        write('nl', base + '__tokens', '\n'.join(tokens(lines)))
        write('nl', base + '__duals', '\n'.join(
            [l for l in lines if l] + ['d3', '0 1.5', '4 0', '7 -2.25', '']))
    mod = os.path.join(TEST, area, 'models', base + '.mod')
    out = os.path.join(TEST, 'read', 'nl', base + '__comments')
    run = ("option presolve 0, pl_linearize 0, auxfiles '', nl_comments 1;\n"
           "model '%s';\nwrite 'g%s';\n" % (mod, out))
    r = subprocess.run([ampl, '-'], input=run, text=True,
                       capture_output=True)
    if r.returncode or r.stderr.strip():
        print(base, r.stdout, r.stderr)
        return 1
    return 0


def damaged(area, base):
    lines = lines_of(area, base)
    n = len(lines)
    write('bad', base + '__trunc50', '\n'.join(lines[:n // 2]) + '\n')
    write('bad', base + '__trunc90', '\n'.join(lines[:n * 9 // 10]) + '\n')
    h = lines[1].split('#')[0].split()
    h[1] = str(int(h[1]) + 1)
    write('bad', base + '__count',
          '\n'.join(lines[:1] + [' ' + ' '.join(h)] + lines[2:]))
    nvar = int(h[0])
    j = next(i for i, l in enumerate(lines) if l.startswith('J'))
    bad = lines[:]
    w = bad[j + 1].split()
    bad[j + 1] = '%d %s' % (nvar + 5, w[1])
    write('bad', base + '__index', '\n'.join(bad))
    o = next((i for i, l in enumerate(lines) if re.match(r'^o\d', l)), None)
    if o is not None:
        bad = lines[:]
        bad[o] = 'o999'
        write('bad', base + '__opcode', '\n'.join(bad))
    bad = lines[:]
    h = bad[9].split('#')[0].split()
    h[1] = '-1'
    bad[9] = ' ' + ' '.join(h)
    write('bad', base + '__comneg', '\n'.join(bad))
    write('bad', base + '__emptyj', '\n'.join(empty_row(lines)))
    bad = lines[:]
    h = bad[1].split('#')[0].split()
    bad[1] = ' ' + ' '.join(['0'] + h[1:])
    write('bad', base + '__nvar0', '\n'.join(bad))
    s = header_lines(lines)
    write('bad', base + '__segment',
          '\n'.join(lines[:s] + ['Q0 1'] + lines[s:]))


NAMES_BASE = 'svc_suf'
LONG_NAME = 'x[' + ''.join('%05d' % i for i in range(119)) + 'ok]'


def name_line(kind, i, name):
    """A line of svc/namecheck.c: length, checksum, first characters."""
    total = 0
    for ch in name.encode():
        total = (31 * total + ch) & 0xffff
    return '%s %d %d %d %s\n' % (kind, i, len(name), total, name[:32])


def name_listing(lines, changed):
    """The listing of namecheck for the names of an AMPL listing
    (svc/nl/*.names), some variables renamed ({index: name})."""
    out = ''
    for line in lines[1:]:
        kind, i, name = line.split()
        if kind == 'v':
            name = changed.get(int(i), name)
        out += name_line(kind, int(i), name)
    return out


def names():
    """The name files and listings of svc/names."""
    src = os.path.join(TEST, 'svc', 'nl', NAMES_BASE)
    dst = os.path.join(TEST, 'svc', 'names')
    files = {}
    for ext in ('.row', '.col', '.names'):
        with open(src + ext) as f:
            files[ext] = f.read().splitlines()
    assert len(LONG_NAME) == 600
    col_long = files['.col'][:1] + [LONG_NAME] + files['.col'][2:]
    variants = {'crlf': (files['.row'], files['.col'], '\r\n'),
                'long': (files['.row'], col_long, '\n')}
    for sub, (row, col, eol) in variants.items():
        os.makedirs(os.path.join(dst, sub), exist_ok=True)
        for ext, lines in (('.row', row), ('.col', col)):
            path = os.path.join(dst, sub, NAMES_BASE + ext)
            with open(path, 'w', newline='') as f:
                f.write(''.join(l + eol for l in lines))
    for name, changed in (('plain', {}), ('long', {1: LONG_NAME})):
        with open(os.path.join(dst, name + '.names'), 'w', newline='') as f:
            f.write(name_listing(files['.names'], changed))


def main(ampl):
    for sub in ('nl', 'bad'):
        os.makedirs(os.path.join(TEST, 'read', sub), exist_ok=True)
    bad = 0
    for area, base in BASES:
        bad += accepted(area, base, ampl)
        damaged(area, base)
    names()
    return bad


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(1 if main(sys.argv[1]) else 0)

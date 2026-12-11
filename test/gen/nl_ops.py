#!/usr/bin/env python3
"""Operators in AMPL-written .nl files, text and binary.

AMPL has no syntax for the operators logistic (79) and signpow (80): a
model declares them as imported functions, AMPL writes calls of those
functions, and funcs_to_ops() turns the calls into the operators (the
"F" segments are dropped and the header's count of functions is set to
0).  codes() lists the operators a file holds (the generator's
self-check).

A file is split into pieces: the lines (text) or records (binary) that
are not operators or function calls are kept byte for byte.  The binary
layout is that of the readers: one character for a segment or a token,
4-byte integers, 8-byte reals, 2-byte "s" constants, in the byte order
of the machine.  Needs only the Python standard library.
"""
import re
import struct

# Operators with a count of operands after the code; with one and with
# three operands; the others have two.  64 is a piecewise-linear term:
# a count n, then 2n - 1 numbers and a variable.
NARY = {11, 12, 54, 59, 60, 61, 70, 71, 74, 75}
UNARY = {13, 14, 15, 16, 34, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47,
         49, 50, 51, 52, 53, 79}
TERNARY = {35, 65, 72}
PLTERM = 64
HEADER_LINES = 10


class Piece:
    """kind 'o' (args: code), 'f' (function, number of arguments),
    'F' (function, name) or 'raw'; raw is None for a new piece."""

    def __init__(self, kind, args=(), raw=None):
        self.kind, self.args, self.raw = kind, args, raw


def is_binary(data):
    return data[:1] == b'b'


def parse_text(data):
    out = []
    for i, line in enumerate(data.splitlines(keepends=True)):
        w = line.split(b'#')[0].split()
        key = line[:1]
        if i >= HEADER_LINES and w and key == b'o':
            out.append(Piece('o', (int(w[0][1:]),), line))
        elif i >= HEADER_LINES and w and key == b'f':
            out.append(Piece('f', (int(w[0][1:]), int(w[1])), line))
        elif i >= HEADER_LINES and w and key == b'F':
            out.append(Piece('F', (int(w[0][1:]), w[3].decode()), line))
        else:
            out.append(Piece('raw', (), line))
    return out


class Binary:
    """Reader of the binary records after the header."""

    def __init__(self, data, pos, out):
        self.data, self.pos, self.out = data, pos, out
        self.start = pos

    def take(self, fmt):
        v = struct.unpack_from('=' + fmt, self.data, self.pos)
        self.pos += struct.calcsize('=' + fmt)
        return v[0] if len(v) == 1 else v

    def char(self):
        return chr(self.take('B'))

    def string(self):
        n = self.take('i')
        self.pos += n
        return self.data[self.pos - n:self.pos].decode()

    def emit(self, kind='raw', args=()):
        """The bytes read since the last piece, as one piece."""
        raw = self.data[self.start:self.pos]
        if raw:
            self.out.append(Piece(kind, args, raw))
        self.start = self.pos

    def pairs(self, n, fmt='id'):
        self.pos += n * struct.calcsize('=' + fmt)

    def bounds(self, n):
        for _ in range(n):
            kind = self.char()
            self.pairs(1, {'0': 'dd', '3': '', '5': 'ii'}.get(kind, 'd'))

    def expr(self):
        key = self.char()
        if key == 'o':
            self.pos -= 1
            self.emit()
            self.pos += 1
            code = self.take('i')
            self.emit('o', (code,))
            self.operands(code)
        elif key == 'f':
            self.pos -= 1
            self.emit()
            self.pos += 1
            f, n = self.take('ii')
            self.emit('f', (f, n))
            for _ in range(n):
                self.expr()
        elif key == 'h':
            self.string()
        else:
            self.pairs(1, {'n': 'd', 'v': 'i', 'l': 'i', 's': 'h'}[key])

    def operands(self, code):
        if code in NARY:
            n = self.take('i')
        elif code == PLTERM:
            n = 2 * self.take('i')
        else:
            n = 1 if code in UNARY else 3 if code in TERNARY else 2
        for _ in range(n):
            self.expr()

    def segment(self, n_var, n_con):
        key = self.char()
        if key == 'F':
            self.pos -= 1
            self.emit()
            self.pos += 1
            f = self.take('iii')[0]
            self.emit('F', (f, self.string()))
        elif key == 'S':
            kind, n = self.take('ii')
            self.string()
            self.pairs(n, 'id' if kind & 4 else 'ii')
        elif key == 'V':
            nlin = self.take('iii')[1]
            self.pairs(nlin)
            self.expr()
        elif key in 'CLO':
            self.take('ii' if key == 'O' else 'i')
            self.expr()
        elif key in 'dx':
            self.pairs(self.take('i'))
        elif key in 'rb':
            self.bounds(n_con if key == 'r' else n_var)
        elif key == 'k':
            self.pairs(self.take('i'), 'i')
        elif key in 'JG':
            self.pairs(self.take('ii')[1])
        else:
            raise ValueError('segment %r at byte %d' % (key, self.pos - 1))


def parse_binary(data):
    out, pos = [], 0
    for _ in range(HEADER_LINES):
        end = data.index(b'\n', pos) + 1
        out.append(Piece('raw', (), data[pos:end]))
        pos = end
    n_var, n_con = (int(x) for x in out[1].raw.split()[:2])
    b = Binary(data, pos, out)
    while b.pos < len(data):
        b.segment(n_var, n_con)
    b.emit()
    return out


def parse(data):
    return parse_binary(data) if is_binary(data) else parse_text(data)


def codes(data):
    """The operator codes in a file, function calls as 'f'."""
    return {p.args[0] if p.kind == 'o' else 'f' for p in parse(data)
            if p.kind in 'of'}


def operator(code, binary):
    if binary:
        return Piece('o', (code,), b'o' + struct.pack('=i', code))
    return Piece('o', (code,), b'o%d\n' % code)


def funcs_to_ops(data, ops):
    """The file with the calls of the functions named in ops
    ({name: (code, number of operands)}) replaced by the operators."""
    binary = is_binary(data)
    pieces = parse(data)
    code = {p.args[0]: ops[p.args[1]] for p in pieces if p.kind == 'F'}
    out = []
    for p in pieces:
        if p.kind == 'f':
            op, nargs = code[p.args[0]]
            assert nargs == p.args[1], (p.args, nargs)
            p = operator(op, binary)
        if p.kind != 'F':
            out.append(p)
    # Line 6 of the header: linear network variables, then functions.
    head = out[5].raw
    out[5] = Piece('raw', (), re.sub(rb'^(\s*\d+\s+)\d+', rb'\g<1>0', head))
    return b''.join(p.raw for p in out)

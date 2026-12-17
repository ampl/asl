#!/usr/bin/env python3
"""Fixtures of test/ops, test/feat and test/svc.

  gen_fixtures.py models         write ops/models/*.mod from the tables below
  gen_fixtures.py nl AMPL [name..]
        for every model of ops/models and feat/models (or the named ones)
        write nl/<name>.nl (text), nlb/<name>.nl (binary) and
        nl/<name>.exp with AMPL, and the AMPL version into
        gen/ampl_version.txt
  gen_fixtures.py check          every op_*, if_* and num_* fixture of
        ops holds the operator it is named after (also run by "nl")

For svc/models the files are written with the .row and .col files of
the names, and AMPL writes beside them (formats of svccheck.c):
  <name>.names     sizes and names in the order of the .nl file
  <name>.nonames   the names the library makes up without .row/.col
  <name>.suf       the nonzero incoming suffix values svccheck declares
  <name>.sufall    all incoming suffix values (ASL_keep_all_suffixes)

"<name>.exp" holds the objective values ("f i value") and constraint
bodies ("c i value") at the start point as AMPL computes them, in the
order of the .nl file (objectives and constraints numbered from 0).

The models place one operator in every context the readers treat
differently: in an objective and in constraints, with a constant
operand, in a product with other terms in the same variables, under a
square, and in a defined variable used by the objective and a constraint.
Needs only the Python standard library.
"""
import os
import re
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True   # no __pycache__ beside the sources
import nl_ops

HERE = os.path.dirname(os.path.abspath(__file__))
TEST = os.path.dirname(HERE)

# name: (function, lower bound, upper bound, start values, constant)
UNARY = {
    'tan':   ('tan',   -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'sinh':  ('sinh',  -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'cosh':  ('cosh',  -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'atan':  ('atan',  -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'asin':  ('asin',  -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'acos':  ('acos',  -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'atanh': ('atanh', -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'asinh': ('asinh', -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'tanh':  ('tanh',  -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'sin':   ('sin',   -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'cos':   ('cos',   -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'exp':   ('exp',   -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'abs':   ('abs',   -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
    'acosh': ('acosh',  1.2, 3.0, (1.7, 2.2, 1.45), 1.5),
    'log10': ('log10',  1.2, 3.0, (1.7, 2.2, 1.45), 1.5),
    'log':   ('log',    1.2, 3.0, (1.7, 2.2, 1.45), 1.5),
    'sqrt':  ('sqrt',   1.2, 3.0, (1.7, 2.2, 1.45), 1.5),
}

UNARY_MODEL = """\
# {f}: in an objective, in constraints, with a constant argument, in
# products with other terms in the same variables, under a square, and
# in a defined variable shared by the objective and a constraint.

var x >= {lo}, <= {hi}, := {a};
var y >= {lo}, <= {hi}, := {b};
var z >= {lo}, <= {hi}, := {c};

var d = {f}((x + y)/2);

minimize o: {f}(x*y) + z*{f}(x) + {f}(y)^2 + {f}({k})*x + d;

s.t. c1: {f}(x)*{f}(z) + d*y <= 100;
s.t. c2: x*{f}((y + z)/2) - z^2 >= -100;
"""

# Operators AMPL has no syntax for.  A model declares them as imported
# functions; nl() replaces the calls by the operators in the files AMPL
# wrote (nl_ops.py) and takes the expected values from the same model
# with the equivalent expression in place of each call.
# name: (operator code, operands, equivalent expression)
FUNC_OPS = {
    'logistic': (79, 1, '(1/(1 + exp(-({0}))))'),
    'signpow':  (80, 2, '(if ({0}) >= 0 then ({0})^({1})'
                        ' else -(-({0}))^({1}))'),
}
FUNC_DECL = """\
# AMPL has no syntax for operator {code}: {name} is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function {name};

"""
FUNC_UNARY = {
    'logistic': ('logistic', -0.6, 0.6, (0.3, -0.2, 0.45), 0.25),
}

# Functions without derivatives (piecewise constant): the points stay
# away from the jumps.  name: expression pattern in {0}
STEP = {
    'ceil':      'ceil({0})',
    'floor':     'floor({0})',
    'round0':    'round({0})',
    'round1':    'round({0}, 1)',
    'trunc0':    'trunc({0})',
    'trunc1':    'trunc({0}, 1)',
    'precision': 'precision({0}, 2)',
}

STEP_MODEL = """\
# {name}: piecewise constant.
# As a factor and as a term, in an objective, in constraints and in a
# shared defined variable.  The start point is away from the jumps.

var x >= 1, <= 2, := 1.23;
var y >= 1, <= 2, := 1.56;
var z >= 1, <= 2, := 1.81;

var d = {fxy} + x*y;

minimize o: {fx}*y^2 + z*{fy} + x*z + d;

s.t. c1: {fz}*x*y + d*z <= 100;
s.t. c2: sin(x)*{fy} - z^2 >= -100;
"""

# name: (pattern in {0} and {1}, start values, constant)
BINARY = {
    'atan2': ('atan2({0}, {1})', (1.3, 0.7, 1.9), 0.8),
    'pow':   ('({0})^({1})',     (1.3, 0.7, 1.9), 0.8),
    'div':   ('({0})/({1})',     (1.3, 0.7, 1.9), 0.8),
    'less':  ('(({0}) less ({1}))', (1.3, 0.7, 1.9), 0.8),
    'mod':   ('(({0}) mod ({1}))',  (1.3, 0.7, 1.9), 0.8),
    'intdiv': ('(({0}) div ({1}))', (1.3, 0.7, 1.9), 0.8),
    'min2':  ('min({0}, {1})',   (1.3, 0.7, 1.9), 0.8),
    'max2':  ('max({0}, {1})',   (1.3, 0.7, 1.9), 0.8),
    'signpow': ('signpow({0}, {1})', (1.3, 0.7, 1.9), 0.8),
}

BINARY_MODEL = """\
# {name}
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

var x >= 0.5, <= 2.5, := {a};
var y >= 0.5, <= 2.5, := {b};
var z >= 0.5, <= 2.5, := {c};

var d = {g_xy_z};

minimize o:
    {g_x_y}
    + z*{g_y_z}
    + {g_x_k}^2
    + {g_k_y}
    + d;

s.t. c1: {g_z_x}*y + d*x <= 100;
s.t. c2: {g_xz_y} - z^2 >= -100;
"""

# Conditions of an if-then-else: name: (condition, comment)
COND = {
    'and':     'x > 0.2 and y < 1',
    'or':      'x > 1 or y < 1',
    'not':     'not (x > y)',
    'ne':      'x != y',
    'eq':      'x == y',
    'lt':      'x < y',
    'le':      'x <= y',
    'ge':      'x >= y',
    'gt':      'x > y',
    'iff':     '(x > 0.2) <==> (y > 1)',
    'implies': 'x > 0.2 ==> y > 1',
    'impelse': '(x > 0.2 ==> y > 1 else z > 1)',
    'forall':  'forall {i in 1..3} v[i] > 0.2',
    'exists':  'exists {i in 1..3} v[i] > 1',
    'atleast': 'atleast 2 {i in 1..3} (v[i] > 0.5)',
    'atmost':  'atmost 1 {i in 1..3} (v[i] > 0.5)',
    'exactly': 'exactly 2 {i in 1..3} (v[i] > 0.5)',
    'notatleast': 'not atleast 2 {i in 1..3} (v[i] > 0.5)',
    'notatmost':  'not atmost 1 {i in 1..3} (v[i] > 0.5)',
    'notexactly': 'not exactly 2 {i in 1..3} (v[i] > 0.5)',
    'alldiff': 'alldiff {i in 1..3} v[i]',
    'count':   'count {i in 1..3} (v[i] > 0.5) >= 2',
    'numberof': 'numberof 0.7 in ({i in 1..3} v[i]) >= 1',
}

# AMPL evaluates these conditions when it writes the file (the operator
# is then not in the file, and neither is the if) unless they are the
# operand of another logical operator: they are written under an exists
# over one element, which AMPL leaves out.
COND_WRAPPED = ('atleast', 'atmost', 'exactly', 'notatleast', 'notatmost',
                'notexactly', 'alldiff')
COND_WRAP = 'exists {{j in 1..1}} ({0})'
COND_WRAP_NOTE = """\
# AMPL evaluates the condition while writing the file unless it is the
# operand of another logical operator: hence the exists over one element,
# which is not written.
"""

COND_MODEL = """\
# A condition with {name} choosing between two nonlinear branches, in an
# objective, in a constraint and in a shared defined variable.  The
# variables stay away from the points where the condition changes.
{note}
var x >= 0.25, <= 0.6, := 0.4;
var y >= 0.65, <= 0.9, := 0.7;
var z >= 1.1, <= 1.6, := 1.3;
var v {{i in 1..3}} >= 0.25 + 0.4*(i - 1), <= 0.6 + 0.4*(i - 1),
    := 0.4 + 0.4*(i - 1);

var d =
    if {cond}
        then x*y else y*z;

minimize o:
    (if {cond}
        then x*y^2 else sin(x) + z^2)
    + z*y + d + sum {{i in 1..3}} v[i]^2;

s.t. c1:
    (if {cond}
        then exp(x) else y*z)
    + x^2 + d*z <= 100;
s.t. c2: x*y*z + v[1]*v[2]*v[3] >= -100;
"""

# Counting operators as numbers (not only in a condition).
COUNT = {
    'count':    'count {i in 1..3} (v[i] > 0.5)',
    'numberof': 'numberof 0.7 in ({i in 1..3} v[i])',
}

COUNT_MODEL = """\
# {name} as a number: a factor of nonlinear terms in an objective, in a
# constraint and in a shared defined variable.

var x >= 0.25, <= 0.6, := 0.4;
var y >= 0.65, <= 0.9, := 0.7;
var z >= 1.1, <= 1.6, := 1.3;
var v {{i in 1..3}} >= 0.25 + 0.4*(i - 1), <= 0.6 + 0.4*(i - 1),
    := 0.4 + 0.4*(i - 1);

var d = ({expr})*x*y;

minimize o:
    ({expr})*y^2
    + z*y + d + sum {{i in 1..3}} v[i]^2;

s.t. c1:
    ({expr})*exp(x)
    + x^2 + d*z <= 100;
s.t. c2: x*y*z + v[1]*v[2]*v[3] >= -100;
"""


FUNNEL = ('var u {{{{1..4}}}} >= 0.5, <= 2.5, := 1.2;\n\n'
          'var d = {g} + x*z;\n\n'
          'minimize o: d^2*u[1] + exp(d)*u[2];\n\n'
          's.t. c1: sin(d)*u[3] + d^3 <= 100;\n'
          's.t. c2: d*u[4]^2 + u[1]*u[2] <= 100;')


# One context per model, for the operators that fail in the models above
# in some reader: which context is affected can then be read off the test
# names.  suffix: (model body in {g}, a pattern of two operands)
SINGLE_BINARY = {
    'vv':   'minimize o: {g_x_y} + z^2;',
    'vc':   'minimize o: {g_x_k} + y*z;',
    'cv':   'minimize o: {g_k_y} + x*z;',
    'ee':   'minimize o: {g_xz_yz} + z^2;',
    'con':  'minimize o: x + y + z;\n\ns.t. c: {g_x_y} + z^2 <= 100;',
    'dv':   ('var d = {g_x_y};\n\nminimize o: d^2 + z;\n\n'
             's.t. c: d + z*x <= 100;'),
    'prod': 'minimize o: z*{g_x_y};',
    # squares, with a constant operand inside the box of the other one: a
    # "less" is then inactive at some points and active at others, and
    # its square has a second derivative only where it is active
    'sq':   ('minimize o: {g_x_m}^2 + x*y;\n\n'
             's.t. c: {g_m_y}^2 + y*z <= 100;'),
    # a plain variable and an expression, the operation being the whole
    # function: the readers then reuse the variable's adjoint cell for
    # the result
    've':   'minimize o: {g_x_yy};\n\ns.t. c: {g_z_xy} <= 100;',
    # a defined variable used nonlinearly by the objective and two
    # constraints with other variables: pfgh_read gives it a Hessian
    # "funnel" (code paths heswork, hfg_fwd that the 'dv' context, a
    # defined variable used once, does not reach)
    'fun':  FUNNEL.format(g='{g_xy_z}'),
    'funvc': FUNNEL.format(g='{g_xy_k}'),
    'funcv': FUNNEL.format(g='{g_k_xy}'),
    # 'fun' with one more unary operation inside an operand: the other
    # form of an operation that carries pointers (see SHIFTED)
    'funsh': FUNNEL.format(g='{g_xy_zs}'),
}
SINGLE_BINARY_OPS = ('atan2', 'less', 'mod', 'intdiv', 'signpow')

# The operators with forms of their own for a constant operand in
# pfgh_read of solvers2, where it walks them without derivatives (it
# crashed there): in the condition of an if and in the argument of floor
# and ceil, a constant second operand, a constant first operand and (in
# a condition) two variables.  The constant 0.2 and the threshold 0.6
# separate the two operand orders in the whole box: x^0.2 >= 0.87 and
# atan2(x, 0.2) >= 1.19, but 0.2^x <= 0.45 and atan2(0.2, x) <= 0.38
# (signpow equals pow there).  So swapped operands select the other
# branch, and floor(g + 0.5) and ceil(g + 0.5) change by 1, at every
# point of the box; a wrong value (0, NaN) selects the other branch too.
IF_OPERAND_OPS = ('pow', 'signpow', 'atan2')
IF_OPERAND = """\
minimize o:
    (if {g_x_k} >= 0.6 then x*y else y^2) + z^2;

s.t. c1: (if {g_k_y} <= 0.6 then x*z else 2*z) + y <= 100;
s.t. c2: (if {g_x_y} >= 0.1 then y*z else x^2) + x <= 100;

# floor and ceil are 1 here, 0 and 2 with the operands swapped
s.t. c3: floor({g_x_k} + 0.5)*x
    + ceil({g_k_y} + 0.5)*y*z <= 100;
"""

def funnel(g):
    """The funnel context for the expression g, as a model body."""
    return FUNNEL.format(g=g).format()


# Further single contexts.  name: (title, model body)
SINGLE_MORE = {
    'op_pow_ve': ('(.)^(.)', SINGLE_BINARY['ve'].format(
        g_x_yy='x^(y*y)', g_z_xy='z^(x*y)')),
    # funnels (see 'fun' above) with operations the funnel code treats
    # apart: a power whose exponent has no derivative, if-then-else with
    # and without a constant branch (the else branch is taken)
    'op_pow_funfloor': ('(.)^floor(.)', funnel('(x*y)^floor(z)')),
    'op_signpow_funfloor': ('signpow(., floor(.))',
                            funnel('signpow(x*y, floor(z))')),
    'op_logistic_fun': ('logistic(.)', funnel('logistic(x*y)')),
    'op_if_fun': ('if . then . else .', funnel(
        '(if x < y then x*y else y*z)')),
    'op_if_funvar': ('if . then . else variable', funnel(
        '(if x < y then x*y else z)')),
    'op_if_funcst': ('if . then . else constant', funnel(
        '(if x < y then x*y else 1.5)')),
    # the same with the then branch taken: its value reaches the result
    # through a copy, which the gradient pass of the funnel once counted
    # besides the branch itself
    'op_if_funthen': ('if . then . else ., then taken', funnel(
        '(if x > y then x*y else y*z)')),
    'op_if_funcstthen': ('if . then . else constant, then taken', funnel(
        '(if x > y then x*y else 1.5)')),
    # the else branch taken, the then branch without derivatives: the
    # copy that ends the else branch is OPCOPY1
    'op_if_funcstelse': ('if . then constant else ., else taken', funnel(
        '(if x < y then 1.5 else x*y)')),
    # conditions on a linear defined variable with a constant term (an
    # affine load), both branches compared with the expected values: the
    # solvers pfgh reader once dropped the constant from the value that
    # the conditions see
    'op_if_dvaffine': ('if on an affine defined variable', (
        'var L = x + y + 1.5;\n\n'
        'minimize o: (if L >= 3 then 10*L else 20*L) + z^2;\n\n'
        's.t. c: (if L <= 3.2 then L*z else 2*z) <= 100;')),
    # the same with a second affine variable K of L: with linelim 0 AMPL
    # writes K as the expression 2*L + 0.5 and the linear term z, and
    # pfgh_read moved the expression's terms to its list ll, so the
    # value of K lost them
    'op_if_dvaffine2': ('if on affine defined variables, linelim 0', (
        'option linelim 0;\n\n'
        'var L = x + y + 1.5;\n'
        'var K = 2*L + z + 0.5;\n\n'
        'minimize o: K + (if K >= 9 then 10*K else 20*K) + z^2;\n\n'
        's.t. c: (if K <= 9.2 then K*z else 2*z) + L <= 100;')),
    # min and max in a defined variable used in three terms with other
    # variables (fewer terms give no funnel): the funnel code follows
    # the chain of the selected operand; a plain-variable operand
    'op_max2_fun3': ('max(., .) in a funnel', (
        'var u {1..3} >= 0.5, <= 2.5, := 1.2;\n\n'
        'var d = x*z + max(x*y, y*z);\n\n'
        'minimize o: sum {i in 1..3} d^2*u[i];')),
    'op_max2_funsq': ('max(., .) in a funnel, a shared operand', (
        'var u {1..3} >= 0.5, <= 2.5, := 1.2;\n\n'
        'var d = x*y + max(x*y, y^2);\n\n'
        'minimize o: sum {i in 1..3} d^2*u[i];')),
    'op_min2_fun3': ('min(., .) in a funnel', (
        'var u {1..3} >= 0.5, <= 2.5, := 1.2;\n\n'
        'var d = x*z + min(x*y, y*z);\n\n'
        'minimize o: sum {i in 1..3} d^2*u[i];')),
    'op_max2_funvar': ('max(variable, .) in a funnel', (
        'var u {1..3} >= 0.5, <= 2.5, := 1.2;\n\n'
        'var d = x*z + max(x, y*z);\n\n'
        'minimize o: sum {i in 1..3} d^2*u[i];')),
    # negative bases, with constant and variable exponents
    'op_signpow_neg': ('signpow(negative, .)',
                       'minimize o: signpow(y - z, 2.5)'
                       ' + z*signpow(y - x, 2)\n'
                       '    + signpow(x - z, y);'),
    # piecewise-linear terms inside nonlinear expressions (written as
    # operator 64 with pl_linearize 0), every breakpoint away from the
    # start point; for the shifted copies (see SHIFTED)
    'op_plterm': ('<<breakpoints; slopes>> .',
                  'var d = <<2.2; 0.5, 1.5>> x + y;\n\n'
                  'minimize o: sin(z*<<2.2; 1, 2>> x)'
                  ' + y*<<1; -1, 1>> z + d^2;\n\n'
                  's.t. c: y*<<1.6, 2.3; 2, -1, 3>> x + d*z <= 100;'),
    # piecewise-linear terms of nonlinear defined variables (AMPL takes
    # only variables as arguments): the Hessian passes the second
    # derivatives of the argument on through the slope
    'op_plterm_dv': ('<<breakpoints; slopes>> defined variable',
                     'var d = x*y;\n\nvar e = y^2 + z;\n\n'
                     'minimize o: <<1; -1, 1>> d + z*<<0.8; -1, 2>> e;\n\n'
                     's.t. c: <<1.5; 2, -1>> d + y*z <= 100;'),
    # if-then-else with constant branches (no derivatives) and with a
    # variable and a constant branch, as factors; for the shifted copies
    'op_if_cst': ('if . then constant else constant', (
        'var d = (if y >= 1.6 then 2 else 3)*z + x;\n\n'
        'minimize o: y*z + (if x >= 1.6 then 1 else 2)*y + d*x;\n\n'
        's.t. c: (if x >= 1 then x else 1)*y + y*z <= 30;')),
}

# Negative bases in the constant-base and constant-exponent forms.
NEGATIVE_SIGNPOW = {
    'op_signpow_negbase': """\
# Negative constant base, alone in an objective.

var y >= 0.5, <= 2, := 1.25;

minimize o: signpow(-2, y);
""",
    'op_signpow_neggroup': """\
# Negative constant base in a partially separable group of a sum.

var x >= 0.5, <= 2, := 1.25;
var y >= 0.5, <= 2, := 0.8;

minimize o: signpow(-2, x + y) + sin(x);
""",
    'op_signpow_negvar': """\
# Negative variable base with a nonintegral constant exponent at x0.

var x >= -2, <= -0.5, := -1.25;

minimize o: signpow(x, 2.5);
""",
}

# precision(x, n) with more significant digits than a double holds: the
# value is x itself.  The evaluators format x into a small buffer.  The
# arguments are piecewise constant (round), so that precision, whose
# derivative the readers take as 0, is constant near the points and the
# finite differences agree.  (AMPL itself fails on n = 500 at 1e-300,
# beyond the buffer of its dtoa: the second model stays below that.)
PRECISION_LONG = {
    'op_precision_n40': """\
# precision(., 40) of a value with many digits (round(., 1) of a point
# away from the jumps): more digits than a double holds, so the value is
# the argument.  In an objective, in a constraint and in a shared
# defined variable.

var x >= 1, <= 2, := 1.23;
var y >= 1, <= 2, := 1.56;

var d = precision(round(x*y, 1), 40) + x;

minimize o: precision(round(x, 1), 40)*y^2 + d;

s.t. c: precision(round(y, 1), 40)*x + d*y <= 100;
""",
    'op_precision_n300': """\
# precision(., 300) of 1e-300 (times round(.) of a point away from the
# jumps), a value with hundreds of significant digits.  In an
# objective, in a constraint and in a shared defined variable.

var x >= 1, <= 2, := 1.23;
var y >= 1, <= 2, := 1.56;

var d = precision(1e-300*round(x), 300) + y;

minimize o: precision(1e-300*round(x), 300)*y^2 + d;

s.t. c: precision(1e-300*round(y), 300) + d*y <= 100;
""",
}

SINGLE_STEP = {
    'term': 'minimize o: {f3x} + y^2*z;',
    'fac':  'minimize o: {f3x}*y^2;',
    'var':  'minimize o: {fx}*y^2;',
    'con':  'minimize o: x + y + z;\n\ns.t. c: {f3x}*y^2 <= 100;',
    'dv':   ('var d = {f3x};\n\nminimize o: d*y^2 + z;\n\n'
             's.t. c: d + z*x <= 100;'),
}
SINGLE_STEP_OPS = ('round0', 'round1', 'trunc0', 'trunc1', 'precision')

SINGLE_HEAD = """\
# {name}: one context ({ctx}).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

"""


def write(name, text):
    for f, (code, _, _) in FUNC_OPS.items():
        if f + '(' in text:
            head, rest = text.split('\n\n', 1)
            text = (head + '\n\n' + FUNC_DECL.format(code=code, name=f)
                    + rest)
    write_text(name, text)


def write_text(name, text):
    for line in text.splitlines():
        assert len(line) <= 80, (name, line)
    with open(os.path.join(TEST, 'ops', 'models', name + '.mod'), 'w',
              newline='\n') as f:
        f.write(text)


# Combinations (cmb_*): compositions f(g(.)) of the smooth unary
# functions, every one outer and inner once per fixture, the inner value
# mapped into the outer function's domain by u/(1 + u^2); the terms spread
# over objectives, constraints and defined variables of each class AMPL
# distinguishes (used by objectives and constraints, by several
# constraints, by several objectives, by one constraint, by one
# objective) and a defined variable of defined variables.
CHAIN_FUNCS = [n for n in UNARY if n != 'abs']
CHAIN_SHIFTS = (1, 7)
CHAIN_TERMS = 20    # the first functions again, with another inner one

CHAIN_MODEL = """\
# Compositions of the smooth unary functions: outer f_i, inner f_(i+{s})
# of {n} (terms 16-19: inner f_(i+{s}+3)); the inner values u_i are
# single-use defined variables, mapped into the outer domain by
# u/(1 + u^2).  The terms are in objectives, constraints and defined
# variables of every class, and in a defined variable of defined ones.

var v{{1..6}} >= -1, <= 1;
let v[1] := 0.3; let v[2] := -0.2; let v[3] := 0.45;
let v[4] := 0.7; let v[5] := -0.55; let v[6] := 0.15;

# objectives and constraints
var db = {t5}
    + 0.5*{t6};
# two constraints
var dc = {t7}
    *{t8};
# two objectives
var dO = {t9}
    + v[1]*{t10};
# one constraint
var dc1 = {t11}
    - {t12};
# one objective
var do1 = {t13}
    /(2 + {t14}^2);
# defined variables of defined ones
var dch = exp(db/8) + dc1*v[2];

minimize o:
    {t0}
    + {t1}
    + {t2}
    + {t3}
      *{t4}
    + db + dO;
maximize o2: dO*v[5] + do1 + db;

s.t. c1: {t15}
    + db*v[3] <= 100;
s.t. c2: db^2
    + {t16} >= -100;
s.t. c3: dc
    + {t17} <= 100;
s.t. c4: dc*v[4] >= -100;
s.t. c5: dch
    + {t18} <= 100;
s.t. c6: {t19}
    + dch*v[6] >= -100;
"""


def chain_term(i, s):
    n = len(CHAIN_FUNCS)
    fo = CHAIN_FUNCS[i % n]
    fi = CHAIN_FUNCS[(i + s + (3 if i >= n else 0)) % n]
    _, lo, hi, _, _ = UNARY[fo]
    _, li, hi2, _, _ = UNARY[fi]
    mo, ro = (lo + hi) / 2, 0.9 * (hi - lo) / 2
    mi, ri = (li + hi2) / 2, 0.9 * (hi2 - li) / 2
    a, b, c = (i % 6) + 1, ((i + 2) % 6) + 1, ((i + 4) % 6) + 1
    inner = '%s(%g + %g*(v[%d]*v[%d] + v[%d])/4)' % (fi, mi, ri, a, b, c)
    return '%s(%g + %g*u%d)' % (fo, mo, ro, i), inner


def chain_model(s):
    terms, defs = {}, []
    for i in range(CHAIN_TERMS):
        outer, inner = chain_term(i, s)
        terms['t%d' % i] = outer
        defs.append('var u%d = %s;\n' % (i, inner))
    # The inner values as single-use defined variables u_i, mapped by
    # u/(1 + u^2) into the outer domain.
    for i in range(CHAIN_TERMS):
        terms['t%d' % i] = terms['t%d' % i].replace(
            'u%d)' % i, '(u%d/(1 + u%d^2)))' % (i, i))
    body = CHAIN_MODEL.format(s=s, n=len(CHAIN_FUNCS), **terms)
    mark = '# objectives and constraints\n'
    head, rest = body.split(mark, 1)
    return head + '# inner values\n' + ''.join(defs) + '\n' + mark + rest


NARY_MODEL = """\
# Operators with several operands: min and max of five operands (a
# constant, variables, expressions, a defined variable), a long sum, if
# with nonlinear branches and nested if, the forms of ^ (variable and
# constant base and exponent, negative and fractional exponents), a
# defined variable as base and inside min and max.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;
var w >= 0.5, <= 2.5, := 1.1;

var d = sin(x*y) + z;

minimize o:
    max(x*y, z^2, sin(w), 1.2, d)
    + min(x, y*z, exp(w/3), 2.1, d^2)
    + x*y + y*z + z*w + w*x + sin(x) + cos(y) + log(z) + sqrt(w);

s.t. c1: (if x*y > z then exp(x/3)*y else log(z + 1)*w) <= 100;
s.t. c2: (if (x > y and z < 2) or w >= 1
          then (if y*z > 1 then y^z else z^y) else 0) >= -100;
s.t. c3: max(min(x, y), min(z, w), abs(x - y)*w) <= 100;
s.t. c4: (x*y)^(z/2) + 2^w + x^(-1.5) + (y + z)^3 + w^0.5 >= -100;
s.t. c5: d^w + max(d, x)*min(d, y) <= 100;
"""


NONSMOOTH_MODEL = """\
# abs, min, max, if and a piecewise-linear term inside defined variables
# of every class (used by objectives and constraints, by several
# constraints, by several objectives, by one constraint, by one
# objective), in products with other terms in the same variables, and a
# defined variable of such defined variables.  The start point is away
# from the kinks.

var x >= -2, <= 2, := 0.7;
var y >= -2, <= 2, := -0.4;
var z >= -2, <= 2, := 1.3;
var w >= -2, <= 2, := 0.25;

# objectives and constraints
var db = abs(x*y - z) + max(x, y*z, w^2);
# two constraints
var dc = (if x*z > y then sin(x)*z else x*y^2) + min(y, z - x);
# two objectives
var dO = max(x - y, z*w)*exp(w/2);
# one constraint
var dc1 = <<0, 1; -1, 0.5, 2>> x + abs(z)*w*y;
# one objective
var do1 = min(x^2, y^2 + 0.1, z)*y;
# defined variables of defined ones
var dch = max(db, dc)*abs(dc1) + (if db > dO then db*dO else dO^2);

minimize o: db*x + dO + do1 + z^2;
maximize o2: dO*y - db;

s.t. c1: db + x*w <= 100;
s.t. c2: dc*z + y >= -100;
s.t. c3: dc^2 <= 100;
s.t. c4: dc1*dc1 + dch >= -100;
"""

# The smallest models with a counting operator as a number: the operator
# first, then two more terms, so that the evaluator must go on at the
# right place after it.  name: expression
MINIMAL = {
    'num_numberof_min': 'numberof 1 in ({i in 1..2} v[i])',
    'num_count_min': 'count {i in 1..2} (v[i] > 1.5)',
}
MINIMAL_MODEL = """\
# {name}: the counting operator as the first term of an objective.

var v {{i in 1..2}} >= 0.1, <= 5, := i;

minimize o: {expr} + v[1]*v[2] + sin(v[2]);
"""


def write_minimal():
    for name, expr in MINIMAL.items():
        write(name, MINIMAL_MODEL.format(name=name, expr=expr))


# Shifted copies.  The solvers2 readers write an operation that carries
# pointers (less, if, min and max, the list operators, a power with a
# constant exponent, ...) in one of two forms, depending on whether the
# pointers would be aligned where the operation happens to start.  One
# more unary term in front flips the form in fg_read, two terms flip it
# in pfgh_read: <name>_s1 and <name>_s2 are <name> with one and two
# terms in a variable of their own in front of every function body.
# (In a funnel only an operation inside an operand moves the form in
# pfgh_read: the context 'funsh'.  count, numberof and alldiff carry no
# pointers and have one form.)
SHIFTED = ('op_less_vv', 'op_less_vc', 'op_less_cv', 'op_less_sq',
           'op_signpow_vc',
           'op_min2', 'op_max2', 'if_forall', 'if_exists',
           'op_pow', 'if_and', 'if_or', 'if_impelse', 'op_plterm',
           'op_if_cst')
SHIFTS = {'s1': 'sin(pad)', 's2': 'sin(pad) + cos(pad)'}
SHIFT_NOTE = """\
# Shifted copy of {base}:
# {terms} in front of every function body (see SHIFTED in
# gen_fixtures.py).
var pad >= 0.5, <= 2.5, := 1.1;

"""
BODY_HEAD = re.compile(r'(?m)^(minimize \w+:|s\.t\. \w+:|var \w+ =)\s+')


def write_shifted():
    """The shifted copies of the models named in SHIFTED."""
    for base in SHIFTED:
        with open(os.path.join(TEST, 'ops', 'models', base + '.mod')) as f:
            text = f.read()
        for suffix, terms in SHIFTS.items():
            note = SHIFT_NOTE.format(base=base, terms=terms)
            body = BODY_HEAD.sub(r'\1 %s +\n    ' % terms, text)
            head, rest = body.split('\n\n', 1)
            write_text('%s_%s' % (base, suffix),
                       head + '\n\n' + note + rest)


def write_combinations():
    for s in CHAIN_SHIFTS:
        write('cmb_chain%d' % s, chain_model(s))
    write('cmb_nary', NARY_MODEL)
    write('cmb_nonsmooth', NONSMOOTH_MODEL)

def models():
    write_combinations()
    for name, (f, lo, hi, (a, b, c), k) in UNARY.items():
        write('op_' + name, UNARY_MODEL.format(f=f, lo=lo, hi=hi, a=a, b=b,
                                               c=c, k=k))
    # the same model without the constant argument: AMPL would have to
    # evaluate the function, which it does not have
    noconst = UNARY_MODEL.replace(' + {f}({k})*x', '').replace(
        ', with a constant argument, in\n', ', in\n')
    for name, (f, lo, hi, (a, b, c), k) in FUNC_UNARY.items():
        write('op_' + name, noconst.format(f=f, lo=lo, hi=hi, a=a, b=b,
                                           c=c))
    for name, (title, body) in SINGLE_MORE.items():
        ctx = name.split('_')[-1]
        write(name, SINGLE_HEAD.format(name=title, ctx=ctx) + body + '\n')
    for name, body in NEGATIVE_SIGNPOW.items():
        write(name, body)
    for name, body in PRECISION_LONG.items():
        write(name, body)
    write_minimal()
    for name, pat in STEP.items():
        write('op_' + name, STEP_MODEL.format(
            name=pat.format('.'), fx=pat.format('3*x'), fy=pat.format('2.7*y'),
            fz=pat.format('z'), fxy=pat.format('x + y')))
    for name, (pat, (a, b, c), k) in BINARY.items():
        g = pat.format
        write('op_' + name, BINARY_MODEL.format(
            name=g('.', '.'), a=a, b=b, c=c, g_xy_z=g('x + y', 'z'),
            g_x_y=g('x', 'y'), g_y_z=g('y', 'z'), g_x_k=g('x', k),
            g_k_y=g(k, 'y'), g_z_x=g('z', 'x'), g_xz_y=g('x*z', 'y')))
    for name in SINGLE_BINARY_OPS:
        g = BINARY[name][0].format
        for ctx, body in SINGLE_BINARY.items():
            write('op_%s_%s' % (name, ctx),
                  SINGLE_HEAD.format(name=g('.', '.'), ctx=ctx)
                  + body.format(g_x_y=g('x', 'y'), g_x_k=g('x', 0.8),
                                g_k_y=g(0.8, 'y'),
                                g_xz_yz=g('x*z', 'y + z'),
                                g_x_yy=g('x', 'y*y'), g_z_xy=g('z', 'x*y'),
                                g_x_m=g('x', 1.5), g_m_y=g(1.5, 'y'),
                                g_xy_z=g('x*y', 'z'),
                                g_xy_zs=g('x*y', 'z + sin(y)'),
                                g_xy_k=g('x*y', 0.8),
                                g_k_xy=g(0.8, 'x*y')) + '\n')
    for name in IF_OPERAND_OPS:
        g = BINARY[name][0].format
        write('op_%s_if' % name,
              SINGLE_HEAD.format(name=g('.', '.'), ctx='if')
              + IF_OPERAND.format(g_x_k=g('x', 0.2), g_k_y=g(0.2, 'y'),
                                  g_x_y=g('x', 'y')))
    for name in SINGLE_STEP_OPS:
        f = STEP[name].format
        for ctx, body in SINGLE_STEP.items():
            write('op_%s_%s' % (name, ctx),
                  SINGLE_HEAD.format(name=f('.'), ctx=ctx)
                  + body.format(f3x=f('3*x'), fx=f('x')) + '\n')
    for name, cond in COND.items():
        note = ''
        if name in COND_WRAPPED:
            cond, note = COND_WRAP.format(cond), COND_WRAP_NOTE
        write('if_' + name, COND_MODEL.format(name=name, cond=cond,
                                              note=note))
    for name, expr in COUNT.items():
        write('num_' + name, COUNT_MODEL.format(name=name, expr=expr))
    write_shifted()


RUN_MODEL = """\
option presolve 0, pl_linearize 0, auxfiles '';
model '{mod}';
"""
RUN_WRITE = """\
write 'g{nl}';
write 'b{nlb}';
"""
RUN_EXP = """\
printf {{i in 1.._snobjs}} "f %d %.17g\\n", i - 1, _sobj[i] > '{exp}';
printf {{i in 1.._sncons}} "c %d %.17g\\n", i - 1, _scon[i].body >> '{exp}';
"""
RUN = RUN_MODEL + RUN_WRITE + RUN_EXP


SVC_NAMES = """\
option auxfiles rc;
write 'g{nl}';
write 'b{nlb}';
printf "sizes %d %d %d %d\\n", _snvars, _sncons, _snobjs, _snlogcons
    > '{out}.names';
printf {{j in 1.._snvars}} "v %d %s\\n", j - 1, _svarname[j] >> '{out}.names';
printf {{i in 1.._sncons}} "c %d %s\\n", i - 1, _sconname[i] >> '{out}.names';
printf {{i in 1.._snlogcons}} "l %d %s\\n", i - 1, _slogconname[i]
    >> '{out}.names';
printf {{k in 1.._snobjs}} "o %d %s\\n", k - 1, _sobjname[k] >> '{out}.names';
printf "sizes %d %d %d %d\\n", _snvars, _sncons, _snobjs, _snlogcons
    > '{out}.nonames';
printf {{j in 1.._snvars}} "v %d _svar[%d]\\n", j - 1, j >> '{out}.nonames';
printf {{i in 1.._sncons}} "c %d _scon[%d]\\n", i - 1, i >> '{out}.nonames';
printf {{i in 1.._snlogcons}} "l %d _slogcon[%d]\\n", i - 1, i
    >> '{out}.nonames';
printf {{k in 1.._snobjs}} "o %d _sobj[%d]\\n", k - 1, k >> '{out}.nonames';
"""

# Entities of each suffix kind in AMPL's solver order: (count, entity).
SUF_KINDS = (('_snvars', '_svar[{i}]'), ('_sncons', '_scon[{i}]'),
             ('_snobjs', '_sobj[{i}]'), ('1', 'Initial'))
# Suffixes the program svccheck.c does not declare.
SVC_UNDECLARED = ('ux',)


# Suffixes AMPL itself writes (piecewise-linear terms for MIP solvers).
# AMPL shows them on no entity of the solver's order, so their expected
# values are those of the .nl file.
SYSTEM_SUFFIXES = ('sos', 'sosref')


def suffixes(mod):
    """(name, integer) of the IN suffixes declared in a model."""
    out = []
    for line in open(mod):
        w = line.replace(';', ' ').split()
        if len(w) > 2 and w[0] == 'suffix' and w[-1] == 'IN':
            out.append((w[1], w[2] == 'integer'))
    return sorted(out)


def suffix_listing(mod, out):
    """AMPL statements printing the incoming suffixes as svccheck does:
    by kind, then by name, nonzero entries only, a kind only if the
    suffix has a nonzero value on it (AMPL writes no others)."""
    run = 'printf "" > \'{0}.suf\';\nprintf "" > \'{0}.sufall\';\n'
    run = run.format(out)
    for k, (count, ent) in enumerate(SUF_KINDS):
        for name, integer in suffixes(mod):
            e = ent.format(i='i') + '.' + name
            head = 'S %d %s' % (k, name)
            fmt = '%d %d' if integer else '%d %.17g'
            files = ['sufall'] + ([] if name in SVC_UNDECLARED else ['suf'])
            for f in files:
                run += ('if card({{i in 1..{c}: {e} != 0}}) > 0 then {{\n'
                        '  printf "{h}\\n" >> \'{o}.{f}\';\n'
                        '  printf {{i in 1..{c}: {e} != 0}} "{fmt}\\n",'
                        ' i - 1, {e} >> \'{o}.{f}\';\n}}\n').format(
                            c=count, e=e, h=head, o=out, f=f, fmt=fmt)
    return run


def nl_system_suffixes(nlfile):
    """{(kind, name): ['i value', ..]} for SYSTEM_SUFFIXES, nonzero values
    by index, from a text .nl file."""
    blocks, cur, left = {}, None, 0
    for line in open(nlfile):
        w = line.split()
        if left:
            left -= 1
            if cur is not None and float(w[1]) != 0:
                cur.append((int(w[0]), w[1]))
            continue
        if len(w) == 3 and w[0][0] == 'S' and w[0][1:].isdigit():
            k, left = int(w[0][1:]), int(w[1])
            cur = None
            if w[2] in SYSTEM_SUFFIXES:
                cur = blocks[(k & 3, w[2])] = []
    return {key: ['%d %s' % e for e in sorted(v)]
            for key, v in blocks.items()}


def read_blocks(listing):
    blocks, cur = {}, None
    for line in open(listing).read().splitlines():
        w = line.split()
        if w[0] == 'S':
            cur = blocks[(int(w[1]), w[2])] = []
        else:
            cur.append(line)
    return blocks


def add_system_suffixes(out):
    """AMPL's own suffixes, from the .nl file, into the listings."""
    system = nl_system_suffixes(out + '.nl')
    for ext in ('suf', 'sufall'):
        blocks = read_blocks(out + '.' + ext)
        blocks.update(system)
        text = ''
        for (k, name) in sorted(blocks):
            text += 'S %d %s\n' % (k, name)
            text += ''.join(l + '\n' for l in blocks[(k, name)])
        with open(out + '.' + ext, 'w', newline='\n') as f:
            f.write(text)


def nl_svc(ampl, mod, name):
    out = os.path.join(TEST, 'svc', 'nl', name)
    # pl_linearize stays on: AMPL writes the SOS sets of piecewise-linear
    # terms with the suffixes .sos and .sosref, as for a MIP solver.
    run = ('option presolve 0;\nmodel \'%s\';\n' % mod
           + SVC_NAMES.format(nl=out,
                              nlb=os.path.join(TEST, 'svc', 'nlb', name),
                              out=out)
           + suffix_listing(mod, out))
    r = subprocess.run([ampl, '-'], input=run, text=True,
                       capture_output=True)
    if not r.returncode:
        add_system_suffixes(out)
    return r


def models_of(area, names):
    mdir = os.path.join(TEST, area, 'models')
    for mod in sorted(os.listdir(mdir)):
        name = mod[:-4]
        if mod.endswith('.mod') and (not names or name in names):
            yield os.path.join(mdir, mod), name


def call_end(text, i):
    """The index after the parenthesis that closes the one at text[i]."""
    depth = 0
    for k in range(i, len(text)):
        depth += (text[k] == '(') - (text[k] == ')')
        if not depth:
            return k + 1
    raise ValueError(text[i:i + 40])


def split_args(text):
    """The arguments of a call: text split at its top-level commas."""
    args, depth, start = [], 0, 0
    for k, ch in enumerate(text):
        depth += (ch in '([{') - (ch in ')]}')
        if ch == ',' and not depth:
            args.append(text[start:k].strip())
            start = k + 1
    return args + [text[start:].strip()]


def equivalent(text):
    """A model with the calls of FUNC_OPS replaced by their equivalent
    expressions and without their declarations."""
    text = re.sub(r'(?m)^function \w+;\n', '', text)
    for name, (_, _, expr) in FUNC_OPS.items():
        while True:
            m = re.search(r'\b%s\(' % name, text)
            if not m:
                break
            end = call_end(text, m.end() - 1)
            args = split_args(text[m.end():end - 1])
            text = text[:m.start()] + expr.format(*args) + text[end:]
    return text


def run_ampl(ampl, run):
    """Runs AMPL statements; the output if something went wrong."""
    r = subprocess.run([ampl, '-'], input=run, text=True,
                       capture_output=True)
    if r.returncode or r.stderr.strip() or 'rror' in r.stdout:
        return r.stdout + r.stderr or 'failed'
    return ''


def nl_funcs(ampl, mod, files):
    """A model with FUNC_OPS: AMPL writes calls of imported functions
    (it cannot evaluate them), which become operators; the expected
    values come from the equivalent model."""
    err = run_ampl(ampl, (RUN_MODEL + RUN_WRITE).format(mod=mod, **files))
    with tempfile.TemporaryDirectory() as tmp:
        eq = os.path.join(tmp, 'equivalent.mod')
        with open(mod) as f, open(eq, 'w') as g:
            g.write(equivalent(f.read()))
        err += run_ampl(ampl, (RUN_MODEL + RUN_EXP).format(mod=eq, **files))
    ops = {name: v[:2] for name, v in FUNC_OPS.items()}
    for key in () if err else ('nl', 'nlb'):
        with open(files[key] + '.nl', 'rb') as f:
            data = nl_ops.funcs_to_ops(f.read(), ops)
        with open(files[key] + '.nl', 'wb') as f:
            f.write(data)
    return err


def nl_model(ampl, area, mod, name):
    """Text and binary .nl and .exp of one model of ops or feat."""
    files = {'nl': os.path.join(TEST, area, 'nl', name),
             'nlb': os.path.join(TEST, area, 'nlb', name),
             'exp': os.path.join(TEST, area, 'nl', name + '.exp')}
    if os.path.exists(files['exp']):
        os.remove(files['exp'])
    with open(mod) as f:
        funcs = re.search(r'(?m)^function \w+;', f.read())
    if funcs:
        return nl_funcs(ampl, mod, files)
    return run_ampl(ampl, RUN.format(mod=mod, **files))


VERSION_FILE = os.path.join(HERE, 'ampl_version.txt')
VERSION_HEAD = """\
# Written by gen_fixtures.py: the version of AMPL that wrote each fixture
# (area/name version).  Other versions may write other files for the
# same model.
"""


def record_version(ampl, done):
    """Notes AMPL's version for the fixtures just written."""
    r = subprocess.run([ampl, '-v'], input='', text=True,
                       capture_output=True)
    m = re.search(r'AMPL Version (\d+)', r.stdout + r.stderr)
    if not m:	# "unknown" would mix versions silently
        sys.exit('no version in the output of "%s -v": %s'
                 % (ampl, (r.stdout + r.stderr).strip()[:200]))
    versions = {}
    if os.path.exists(VERSION_FILE):
        with open(VERSION_FILE) as f:
            versions = dict(l.split() for l in f if l[:1] not in '#\n')
    versions.update({key: m.group(1) for key in done})
    # Drop the entries of fixtures that no longer exist (renamed, or no
    # longer generated).
    versions = {key: v for key, v in versions.items()
                if os.path.exists(os.path.join(
                    TEST, key.split('/')[0], 'nl', key.split('/')[1] + '.nl'))}
    with open(VERSION_FILE, 'w', newline='\n') as f:
        f.write(VERSION_HEAD)
        f.write(''.join('%s %s\n' % kv for kv in sorted(versions.items())))


# The operator codes a fixture of ops must hold, by the operator in its
# name.  AMPL writes "a ==> b" as "not a or b".
OPCODES = {
    'tan': 38, 'sinh': 40, 'cosh': 45, 'atan': 49, 'asin': 51, 'acos': 53,
    'atanh': 47, 'asinh': 50, 'tanh': 37, 'sin': 41, 'cos': 46, 'exp': 44,
    'abs': 15, 'acosh': 52, 'log10': 42, 'log': 43, 'sqrt': 39,
    'logistic': 79, 'ceil': 14, 'floor': 13, 'round0': 57, 'round1': 57,
    'trunc0': 58, 'trunc1': 58, 'precision': 56, 'atan2': 48, 'pow': 5,
    'div': 3, 'less': 6, 'mod': 4, 'intdiv': 55, 'min2': 11, 'max2': 12,
    'signpow': 80, 'if': 35, 'and': 21, 'or': 20, 'not': 34, 'ne': 30,
    'eq': 24, 'lt': 22, 'le': 23, 'ge': 28, 'gt': 29, 'iff': 73,
    'implies': (20, 34), 'impelse': 72, 'forall': 70, 'exists': 71,
    'atleast': 62, 'atmost': 63, 'exactly': 66, 'notatleast': 67,
    'notatmost': 68, 'notexactly': 69, 'alldiff': 74, 'count': 59,
    'numberof': 60, 'plterm': 64,
}


def required_codes(name):
    """The codes the fixture called name must hold (None: no rule)."""
    kind, _, rest = name.partition('_')
    if kind not in ('op', 'if', 'num'):
        return None
    codes = OPCODES[rest.split('_')[0]]
    need = set(codes) if isinstance(codes, tuple) else {codes}
    if kind == 'if':
        need.add(35)
    if name.endswith('floor'):
        need.add(OPCODES['floor'])
    return need


def check_ops():
    """Every op_*, if_* and num_* fixture of ops, text and binary, holds
    the operator of its name and no function call."""
    bad = 0
    for sub in ('nl', 'nlb'):
        d = os.path.join(TEST, 'ops', sub)
        for f in sorted(os.listdir(d)):
            need = required_codes(f[:-3]) if f.endswith('.nl') else None
            if need is None:
                continue
            with open(os.path.join(d, f), 'rb') as g:
                have = nl_ops.codes(g.read())
            if not need <= have or 'f' in have:
                bad += 1
                print('ops/%s/%s: operators %s, expected %s' % (
                    sub, f, sorted(map(str, have)), sorted(need)))
    return bad


def nl(ampl, names):
    bad, done = 0, []
    for mod, name in models_of('svc', names):
        r = nl_svc(ampl, mod, name)
        done.append('svc/' + name)
        if r.returncode or r.stderr.strip() or 'rror' in r.stdout:
            bad += 1
            print('%s: %s%s' % (name, r.stdout, r.stderr))
    for area in ('ops', 'feat'):
        for mod, name in models_of(area, names):
            err = nl_model(ampl, area, mod, name)
            done.append('%s/%s' % (area, name))
            if err:
                bad += 1
                print('%s: %s' % (name, err))
    record_version(ampl, done)
    return bad + check_ops()


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'models':
        models()
    elif len(sys.argv) > 2 and sys.argv[1] == 'nl':
        sys.exit(1 if nl(sys.argv[2], sys.argv[3:]) else 0)
    elif len(sys.argv) > 1 and sys.argv[1] == 'check':
        sys.exit(1 if check_ops() else 0)
    else:
        sys.exit(__doc__)

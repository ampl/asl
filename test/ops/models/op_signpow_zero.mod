# signpow(., .) with a zero base at the start point: a base expression
# that is 0 there (a - b with a = b), and the constant base 0 with a
# variable exponent.  signpow(0, R) is 0 for R > 0; the rest of the
# expression (here a factor x and a sum) must still be evaluated, with
# and without derivatives.  Exponents above 2 keep the second
# derivatives finite and continuous at the zero base.  The exponents
# select the operators of the solvers2 evaluator: 3 a constant integer,
# 2.5 another constant, p a variable.

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var a >= 0.2, <= 0.8, := 0.5;
var b >= 0.2, <= 0.8, := 0.5;
var x >= 0.5, <= 2.5, := 0.7;
var p >= 2.5, <= 3.5, := 3;

minimize o:
    x*(signpow(a - b, 3) + 1)
    + x*(signpow(a - b, p) + 1);

s.t. c1: x*(signpow(a - b, 3) + 1) <= 5;
s.t. c2: x*(signpow(0, p) + 1) + a <= 5;
s.t. c3: x*(signpow(a - b, 2.5) + 1) <= 5;

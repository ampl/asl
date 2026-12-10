# signpow(., .)
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = signpow(x + y, z);

minimize o:
    signpow(x, y)
    + z*signpow(y, z)
    + signpow(x, 0.8)^2
    + signpow(0.8, y)
    + d;

s.t. c1: signpow(z, x)*y + d*x <= 100;
s.t. c2: signpow(x*z, y) - z^2 >= -100;

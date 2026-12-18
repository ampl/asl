# signpow(., .): one context (if).

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o:
    (if signpow(x, 0.2) >= 0.6 then x*y else y^2) + z^2;

s.t. c1: (if signpow(0.2, y) <= 0.6 then x*z else 2*z) + y <= 100;
s.t. c2: (if signpow(x, y) >= 0.1 then y*z else x^2) + x <= 100;

# floor and ceil are 1 here, 0 and 2 with the operands swapped
s.t. c3: floor(signpow(x, 0.2) + 0.5)*x
    + ceil(signpow(0.2, y) + 0.5)*y*z <= 100;

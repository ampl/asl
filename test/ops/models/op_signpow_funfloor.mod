# signpow(., floor(.)): one context (funfloor).

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var u {1..4} >= 0.5, <= 2.5, := 1.2;

var d = signpow(x*y, floor(z)) + x*z;

minimize o: d^2*u[1] + exp(d)*u[2];

s.t. c1: sin(d)*u[3] + d^3 <= 100;
s.t. c2: d*u[4]^2 + u[1]*u[2] <= 100;

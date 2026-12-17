# count as a number: a factor of nonlinear terms in an objective, in a
# constraint and in a shared defined variable.

var x >= 0.25, <= 0.6, := 0.4;
var y >= 0.65, <= 0.9, := 0.7;
var z >= 1.1, <= 1.6, := 1.3;
var v {i in 1..3} >= 0.25 + 0.4*(i - 1), <= 0.6 + 0.4*(i - 1),
    := 0.4 + 0.4*(i - 1);

var d = (count {i in 1..3} (v[i] > 0.5))*x*y;

minimize o:
    (count {i in 1..3} (v[i] > 0.5))*y^2
    + z*y + d + sum {i in 1..3} v[i]^2;

s.t. c1:
    (count {i in 1..3} (v[i] > 0.5))*exp(x)
    + x^2 + d*z <= 100;
s.t. c2: x*y*z + v[1]*v[2]*v[3] >= -100;

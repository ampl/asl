# log10: in an objective, in constraints, with a constant argument, in
# products with other terms in the same variables, under a square, and
# in a defined variable shared by the objective and a constraint.

var x >= 1.2, <= 3.0, := 1.7;
var y >= 1.2, <= 3.0, := 2.2;
var z >= 1.2, <= 3.0, := 1.45;

var d = log10((x + y)/2);

minimize o: log10(x*y) + z*log10(x) + log10(y)^2 + log10(1.5)*x + d;

s.t. c1: log10(x)*log10(z) + d*y <= 100;
s.t. c2: x*log10((y + z)/2) - z^2 >= -100;

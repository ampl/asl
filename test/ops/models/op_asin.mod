# asin: in an objective, in constraints, with a constant argument, in
# products with other terms in the same variables, under a square, and
# in a defined variable shared by the objective and a constraint.

var x >= -0.6, <= 0.6, := 0.3;
var y >= -0.6, <= 0.6, := -0.2;
var z >= -0.6, <= 0.6, := 0.45;

var d = asin((x + y)/2);

minimize o: asin(x*y) + z*asin(x) + asin(y)^2 + asin(0.25)*x + d;

s.t. c1: asin(x)*asin(z) + d*y <= 100;
s.t. c2: x*asin((y + z)/2) - z^2 >= -100;

# atan: in an objective, in constraints, with a constant argument, in
# products with other terms in the same variables, under a square, and
# in a defined variable shared by the objective and a constraint.

var x >= -0.6, <= 0.6, := 0.3;
var y >= -0.6, <= 0.6, := -0.2;
var z >= -0.6, <= 0.6, := 0.45;

var d = atan((x + y)/2);

minimize o: atan(x*y) + z*atan(x) + atan(y)^2 + atan(0.25)*x + d;

s.t. c1: atan(x)*atan(z) + d*y <= 100;
s.t. c2: x*atan((y + z)/2) - z^2 >= -100;

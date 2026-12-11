# abs: in an objective, in constraints, with a constant argument, in
# products with other terms in the same variables, under a square, and
# in a defined variable shared by the objective and a constraint.

var x >= -0.6, <= 0.6, := 0.3;
var y >= -0.6, <= 0.6, := -0.2;
var z >= -0.6, <= 0.6, := 0.45;

var d = abs((x + y)/2);

minimize o: abs(x*y) + z*abs(x) + abs(y)^2 + abs(0.25)*x + d;

s.t. c1: abs(x)*abs(z) + d*y <= 100;
s.t. c2: x*abs((y + z)/2) - z^2 >= -100;

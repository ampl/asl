# sqrt: in an objective, in constraints, with a constant argument, in
# products with other terms in the same variables, under a square, and
# in a defined variable shared by the objective and a constraint.

var x >= 1.2, <= 3.0, := 1.7;
var y >= 1.2, <= 3.0, := 2.2;
var z >= 1.2, <= 3.0, := 1.45;

var d = sqrt((x + y)/2);

minimize o: sqrt(x*y) + z*sqrt(x) + sqrt(y)^2 + sqrt(1.5)*x + d;

s.t. c1: sqrt(x)*sqrt(z) + d*y <= 100;
s.t. c2: x*sqrt((y + z)/2) - z^2 >= -100;

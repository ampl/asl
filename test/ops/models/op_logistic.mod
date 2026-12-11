# logistic: in an objective, in constraints, in
# products with other terms in the same variables, under a square, and
# in a defined variable shared by the objective and a constraint.

# AMPL has no syntax for operator 79: logistic is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function logistic;

var x >= -0.6, <= 0.6, := 0.3;
var y >= -0.6, <= 0.6, := -0.2;
var z >= -0.6, <= 0.6, := 0.45;

var d = logistic((x + y)/2);

minimize o: logistic(x*y) + z*logistic(x) + logistic(y)^2 + d;

s.t. c1: logistic(x)*logistic(z) + d*y <= 100;
s.t. c2: x*logistic((y + z)/2) - z^2 >= -100;

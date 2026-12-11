# Imported functions (the test program registers them itself, see
# svc/funccheck.c): in an objective, in constraints, with a constant
# argument, with a string argument, nested, and in a defined variable
# shared by the objective and a constraint.
#   xexpy(a, b) = a*exp(b)
#   quad3(a, b, c) = a*b + b*c^2
#   sel('sq', a) = a^2, sel('cube', a) = a^3

function xexpy;
function quad3;
function sel;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

var d = xexpy(x, y/2);

minimize o: xexpy(x, y) + sel('cube', z) + d + quad3(x, 2.5, d);
minimize o2: quad3(x*y, z, y) + z^2;

s.t. c1: sel('sq', x*y) + xexpy(sel('sq', z), x) + d*y <= 100;
s.t. c2: quad3(x, y, z)*x - z^2 >= -100;
s.t. c3: x + y + z >= -100;

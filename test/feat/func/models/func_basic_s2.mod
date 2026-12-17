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

# Shifted copy of func_basic:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_calls.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

var d = sin(pad) + cos(pad) +
    xexpy(x, y/2);

minimize o: sin(pad) + cos(pad) +
    xexpy(x, y) + sel('cube', z) + d + quad3(x, 2.5, d);
minimize o2: sin(pad) + cos(pad) +
    quad3(x*y, z, y) + z^2;

s.t. c1: sin(pad) + cos(pad) +
    sel('sq', x*y) + xexpy(sel('sq', z), x) + d*y <= 100;
s.t. c2: sin(pad) + cos(pad) +
    quad3(x, y, z)*x - z^2 >= -100;
s.t. c3: sin(pad) + cos(pad) +
    x + y + z >= -100;

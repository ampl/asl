# Imported functions (svc/funccheck.c): a function of two variables, in
# an objective and in a constraint.  z^2 keeps z nonlinear, so that the
# variables have the same order in the model without the functions.

function xexpy;
function quad3;
function sel;

# Shifted copy of func_two:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_calls.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

minimize o: sin(pad) + cos(pad) +
    xexpy(x, y) + z^2;

s.t. c: sin(pad) + cos(pad) +
    xexpy(y, x)*z + z^2 <= 100;

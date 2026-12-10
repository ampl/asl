# Imported functions (svc/funccheck.c): a function of two variables, in
# an objective and in a constraint.  z^2 keeps z nonlinear, so that the
# variables have the same order in the model without the functions.

function xexpy;
function quad3;
function sel;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

minimize o: xexpy(x, y) + z^2;

s.t. c: xexpy(y, x)*z + z^2 <= 100;

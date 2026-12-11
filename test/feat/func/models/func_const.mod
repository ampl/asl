# Imported functions (svc/funccheck.c): constant arguments in each
# position.  The products keep every variable nonlinear, so that the
# variables have the same order in the model without the functions.

function xexpy;
function quad3;
function sel;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

minimize o: xexpy(x, 0.5) + xexpy(2, y) + x*y*z;

s.t. c: quad3(x, 2.5, y) + quad3(1.5, y, z) + x*y*z <= 100;

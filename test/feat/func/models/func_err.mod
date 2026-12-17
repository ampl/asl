# Imported functions that report errors (svc/funccheck.c):
#   fval(a) = a^2, an error for a < 0
#   fder(a) = a^2, no first derivative at a = 0
#   fhes(a) = a^2, no second derivative at a = 0
# At the start point o1 cannot be evaluated, o2 has no gradient, o3 has
# no Hessian; the constraint is defined everywhere.

function fval;
function fder;
function fhes;
function xexpy;

var x >= -2, <= 2, := -1;
var y >= -2, <= 2, := 0;
var z >= -2, <= 2, := 0;

minimize o1: fval(x) + y;
minimize o2: fder(y) + z^2;
minimize o3: fhes(z) + x*y;

s.t. c1: xexpy(x, y) + z <= 100;

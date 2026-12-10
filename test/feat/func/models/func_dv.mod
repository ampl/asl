# Imported functions (svc/funccheck.c): a call that is a defined
# variable, used by the objective and a constraint.

function xexpy;
function quad3;
function sel;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

var d = xexpy(x, y);

minimize o: d + z^2;

s.t. c: d*y + z^2 <= 100;

# Imported functions (svc/funccheck.c): an argument that depends on the
# variables but has no derivative (an if of two constants), next to
# arguments that have one; alone in the objective and in a defined
# variable that the constraints share (a Hessian funnel).

function xexpy;
function quad3;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

var d = quad3(x*z, if y >= 1 then 2 else 3, y^2) + sin(z);

minimize o: quad3(if x >= 1 then 2 else 3, x*y, y^2) + z^2;

s.t. c1: d*y + xexpy(if z >= 0 then 1 else 0.5, x*z) <= 100;
s.t. c2: d^2 - x >= -100;
s.t. c3: d*z + y^2 <= 100;

# Imported functions with nonlinear arguments in defined variables that
# the objective and the constraints share (Hessian funnels): d1 and d2
# with products, powers and an exp; d3 as a property from an equation
# of state in an external library, a function of reduced quantities
# (here 2/x and x/y) inside an expression that several balances use.

function xexpy;
function quad3;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

var d1 = sin(z) + xexpy(x*y, y^2);
var d2 = cos(x) + quad3(x, y*z, exp(z));
var d3 = y*xexpy(2/x, x/y);

minimize o: d1 + d2 + d1*d2 + d3;

s.t. c1: d1*y + d2 <= 100;
s.t. c2: d1 - d2^2 >= -100;
s.t. c3: d3 + x*z <= 50;
s.t. c4: d3*z - y >= -50;

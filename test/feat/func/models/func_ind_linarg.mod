# Imported functions whose arguments are the same linear form with
# different scales and shifts (a correlation called with a load, twice
# the load and the load plus a constant), as partially separable
# readers share them; one call in a defined variable used by two rows.

function xexpy;
function quad3;

var x >= 0.2, <= 2, := 0.7;
var y >= 0.2, <= 2, := 0.5;
var z >= 0.2, <= 2, := 0.9;

var g = quad3(x + y + 1, z, 3*x + 3*y);

minimize o: xexpy(x + y, -0.5*(x + y)) + g + xexpy(2*x + 2*y, -z);

s.t. c1: g*z <= 60;
s.t. c2: xexpy(x + y + 0.5, -(x + y)) + g <= 60;

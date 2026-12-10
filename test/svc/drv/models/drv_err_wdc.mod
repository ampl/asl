# A derivative-only evaluation error in a defined variable that only
# the constraints share: sqrt at 0 at the start point has the value 0
# and no derivative.  The objective does not use it, so its gradient
# has no error there, also after values of the constraints computed
# with want_deriv = 0.

var x >= 0, <= 4, := 0;
var y >= 0, <= 4, := 1;

var s = sqrt(x);

minimize o: x^2 + y^2;

s.t. cs: s*y <= 3;
s.t. cl: s + y <= 5;

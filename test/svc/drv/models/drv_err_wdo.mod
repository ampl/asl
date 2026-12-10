# A derivative-only evaluation error in a defined variable that only
# the objectives share: sqrt at 0 at the start point has the value 0
# and no derivative.  The constraint does not use it, so its gradient
# and the Jacobian have no error there, also after values of the
# objectives computed with want_deriv = 0.

var x >= 0, <= 4, := 0;
var y >= 0, <= 4, := 1;

var s = sqrt(x);

minimize o1: s*y;
minimize o2: s*y + y;

s.t. c: x^2 + y^2 <= 10;

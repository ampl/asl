# A derivative-only evaluation error in a defined variable that the
# objective and the constraint cs share: sqrt at 0 at the start point
# has the value 0 and no derivative.  Every value is defined there.
# The last constraint is linear, so a value call of all constraints
# ends on a linear row.

var x >= 0, <= 4, := 0;
var y >= 0, <= 4, := 1;

var s = sqrt(x);

minimize o: s + y^2;

s.t. cs: s*y <= 3;
s.t. lin: x + y <= 5;

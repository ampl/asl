# Two shared defined variables: p, used by the objective and the
# constraints, and s, used only by the constraints.  sqrt at 0 at the
# start point has the value 0 and no derivative: only the constraints
# meet that error, so the objective's gradient has none there, also
# after values of the constraints computed with want_deriv = 0.

var x >= 0, <= 4, := 0;
var y >= 0, <= 4, := 1;

var p = y^3;
var s = sqrt(x);

minimize o: x^2 + y^2 + p;

s.t. cs: s*y <= 3;
s.t. cb: p + s <= 10;

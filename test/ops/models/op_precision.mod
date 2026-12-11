# precision(., 2): piecewise constant.
# As a factor and as a term, in an objective, in constraints and in a
# shared defined variable.  The start point is away from the jumps.

var x >= 1, <= 2, := 1.23;
var y >= 1, <= 2, := 1.56;
var z >= 1, <= 2, := 1.81;

var d = precision(x + y, 2) + x*y;

minimize o: precision(3*x, 2)*y^2 + z*precision(2.7*y, 2) + x*z + d;

s.t. c1: precision(z, 2)*x*y + d*z <= 100;
s.t. c2: sin(x)*precision(2.7*y, 2) - z^2 >= -100;

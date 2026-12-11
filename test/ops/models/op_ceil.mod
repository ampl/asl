# ceil(.): piecewise constant.
# As a factor and as a term, in an objective, in constraints and in a
# shared defined variable.  The start point is away from the jumps.

var x >= 1, <= 2, := 1.23;
var y >= 1, <= 2, := 1.56;
var z >= 1, <= 2, := 1.81;

var d = ceil(x + y) + x*y;

minimize o: ceil(3*x)*y^2 + z*ceil(2.7*y) + x*z + d;

s.t. c1: ceil(z)*x*y + d*z <= 100;
s.t. c2: sin(x)*ceil(2.7*y) - z^2 >= -100;

# precision(., 40) of a value with many digits (round(., 1) of a point
# away from the jumps): more digits than a double holds, so the value is
# the argument.  In an objective, in a constraint and in a shared
# defined variable.

var x >= 1, <= 2, := 1.23;
var y >= 1, <= 2, := 1.56;

var d = precision(round(x*y, 1), 40) + x;

minimize o: precision(round(x, 1), 40)*y^2 + d;

s.t. c: precision(round(y, 1), 40)*x + d*y <= 100;

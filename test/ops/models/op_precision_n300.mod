# precision(., 300) of 1e-300 (times round(.) of a point away from the
# jumps), a value with hundreds of significant digits.  In an
# objective, in a constraint and in a shared defined variable.

var x >= 1, <= 2, := 1.23;
var y >= 1, <= 2, := 1.56;

var d = precision(1e-300*round(x), 300) + y;

minimize o: precision(1e-300*round(x), 300)*y^2 + d;

s.t. c: precision(1e-300*round(y), 300) + d*y <= 100;

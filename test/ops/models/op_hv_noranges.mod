# Nonlinear only through groups of linear elements (exp of linear forms,
# a square of one): the pfgh readers find no ranges.  Products with
# helper threads (hesvecth) must then be computed serially.

var x := 1;
var y := 2;
var z := 0.5;

minimize o: exp(x + 2*y) + exp(y - z) + (x - z)^2;

s.t. c: x + y + z <= 10;

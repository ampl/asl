# max(., .)
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = max(x + y, z);

minimize o:
    max(x, y)
    + z*max(y, z)
    + max(x, 0.8)^2
    + max(0.8, y)
    + d;

s.t. c1: max(z, x)*y + d*x <= 100;
s.t. c2: max(x*z, y) - z^2 >= -100;

# atan2(., .)
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = atan2(x + y, z);

minimize o:
    atan2(x, y)
    + z*atan2(y, z)
    + atan2(x, 0.8)^2
    + atan2(0.8, y)
    + d;

s.t. c1: atan2(z, x)*y + d*x <= 100;
s.t. c2: atan2(x*z, y) - z^2 >= -100;

# ((.) div (.))
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = ((x + y) div (z));

minimize o:
    ((x) div (y))
    + z*((y) div (z))
    + ((x) div (0.8))^2
    + ((0.8) div (y))
    + d;

s.t. c1: ((z) div (x))*y + d*x <= 100;
s.t. c2: ((x*z) div (y)) - z^2 >= -100;

# ((.) less (.))
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = ((x + y) less (z));

minimize o:
    ((x) less (y))
    + z*((y) less (z))
    + ((x) less (0.8))^2
    + ((0.8) less (y))
    + d;

s.t. c1: ((z) less (x))*y + d*x <= 100;
s.t. c2: ((x*z) less (y)) - z^2 >= -100;

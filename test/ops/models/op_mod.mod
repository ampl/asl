# ((.) mod (.))
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = ((x + y) mod (z));

minimize o:
    ((x) mod (y))
    + z*((y) mod (z))
    + ((x) mod (0.8))^2
    + ((0.8) mod (y))
    + d;

s.t. c1: ((z) mod (x))*y + d*x <= 100;
s.t. c2: ((x*z) mod (y)) - z^2 >= -100;

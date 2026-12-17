# min(., .)
# Both operands variable, either operand constant, operands that are
# expressions, in an objective, in constraints and in a shared defined
# variable.

# Shifted copy of op_min2:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_fixtures.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = sin(pad) + cos(pad) +
    min(x + y, z);

minimize o: sin(pad) + cos(pad) +
    min(x, y)
    + z*min(y, z)
    + min(x, 0.8)^2
    + min(0.8, y)
    + d;

s.t. c1: sin(pad) + cos(pad) +
    min(z, x)*y + d*x <= 100;
s.t. c2: sin(pad) + cos(pad) +
    min(x*z, y) - z^2 >= -100;

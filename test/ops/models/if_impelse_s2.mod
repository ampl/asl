# A condition with impelse choosing between two nonlinear branches, in an
# objective, in a constraint and in a shared defined variable.  The
# variables stay away from the points where the condition changes.

# Shifted copy of if_impelse:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_fixtures.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.25, <= 0.6, := 0.4;
var y >= 0.65, <= 0.9, := 0.7;
var z >= 1.1, <= 1.6, := 1.3;
var v {i in 1..3} >= 0.25 + 0.4*(i - 1), <= 0.6 + 0.4*(i - 1),
    := 0.4 + 0.4*(i - 1);

var d = sin(pad) + cos(pad) +
    if (x > 0.2 ==> y > 1 else z > 1)
        then x*y else y*z;

minimize o: sin(pad) + cos(pad) +
    (if (x > 0.2 ==> y > 1 else z > 1)
        then x*y^2 else sin(x) + z^2)
    + z*y + d + sum {i in 1..3} v[i]^2;

s.t. c1: sin(pad) + cos(pad) +
    (if (x > 0.2 ==> y > 1 else z > 1)
        then exp(x) else y*z)
    + x^2 + d*z <= 100;
s.t. c2: sin(pad) + cos(pad) +
    x*y*z + v[1]*v[2]*v[3] >= -100;

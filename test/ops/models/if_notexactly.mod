# A condition with notexactly choosing between two nonlinear branches, in an
# objective, in a constraint and in a shared defined variable.  The
# variables stay away from the points where the condition changes.
# AMPL evaluates the condition while writing the file unless it is the
# operand of another logical operator: hence the exists over one element,
# which is not written.

var x >= 0.25, <= 0.6, := 0.4;
var y >= 0.65, <= 0.9, := 0.7;
var z >= 1.1, <= 1.6, := 1.3;
var v {i in 1..3} >= 0.25 + 0.4*(i - 1), <= 0.6 + 0.4*(i - 1),
    := 0.4 + 0.4*(i - 1);

var d =
    if exists {j in 1..1} (not exactly 2 {i in 1..3} (v[i] > 0.5))
        then x*y else y*z;

minimize o:
    (if exists {j in 1..1} (not exactly 2 {i in 1..3} (v[i] > 0.5))
        then x*y^2 else sin(x) + z^2)
    + z*y + d + sum {i in 1..3} v[i]^2;

s.t. c1:
    (if exists {j in 1..1} (not exactly 2 {i in 1..3} (v[i] > 0.5))
        then exp(x) else y*z)
    + x^2 + d*z <= 100;
s.t. c2: x*y*z + v[1]*v[2]*v[3] >= -100;

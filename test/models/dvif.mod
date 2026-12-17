# A defined variable with a linear part and a nonlinear part that has no
# derivatives (an if of numbers): fg_read and fgh_read gave the linear
# part no adjoint, so its derivatives were lost (d in a constraint and
# the objective, e as a single-use defined variable).
var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = 2*x + (if x < y then 1 else 2);
var e = 3*z + (if x < y then 1 else 2);

minimize o: e*y^2 + d^2;

s.t. c: d*y + x*z <= 100;

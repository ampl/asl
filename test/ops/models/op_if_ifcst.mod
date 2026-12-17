# if whose chosen branch is another if with two numbers: the inner if
# has no derivatives, and the Hessian of the outer one must take its
# derivative as 0 (as for a number), also when it is chosen.  The
# temperature-dependent coefficient of a heat duty, written as nested
# conditions, as a modeling layer writes it.

var x >= 0.5, <= 4, := 2;
var t >= 200, <= 1500, := 500;

minimize o:
    x*(if t < 298 then t^2 else (if t > 1300 then 1 else 2))
    + x^2 + 1e-4*t^2;

s.t. c1: x*(if t >= 298 then (if t > 1300 then 3 else 4) else t/100) <= 20;

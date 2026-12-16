# As op_if_ifcst, with other operands without derivatives that an if
# chooses: twice a numeric if (objective), a sum of numeric ifs (c1)
# and a max of them (c2).  Their derivative in the Hessian must be 0,
# as for a number.

var x >= 0.5, <= 4, := 2;
var t >= 200, <= 1500, := 500;

minimize o:
    x*(if t < 298 then t^2 else 2*(if t > 1300 then 1 else 2))
    + x^2 + 1e-4*t^2;

s.t. c1: x*(if t >= 298 then (if t > 1300 then 3 else 4)
            + (if t > 400 then 1 else 0) else t/100) <= 20;

s.t. c2: x*(if t >= 298 then max(if t > 1300 then 3 else 4,
                                 if t > 400 then 1 else 0)
            else t/100) <= 20;

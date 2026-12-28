# an if between numbers (no derivatives) to which the enclosing
# expression lends its derivative index: as the then branch of an if,
# as an operand of +, -, min, max and a sum.  solvers2 pfgh_read freed
# that index, gave it out again and mixed two derivatives (wrong
# gradients and Jacobians).
var x := 1.3; var y := 2.1; var z := 0.7;
minimize o: ((if x < 2 then 1.5 else 0.5) + y)*(x*y);
s.t. c1: (if y < 3 then (if x < 2 then 1.5 else 0.5) else x*z)*(x*y) <= 100;
s.t. c2: (if y < 3 then (if x < 2 then 1.5 else 0.5) + y else x*z)*(x*y) <= 100;
s.t. c3: ((if x < 2 then 1.5 else 0.5) - y)*(x*y) <= 100;
s.t. c4: max((if x < 2 then 1.5 else 0.5), x*y, sin(x*y))*(x*y) <= 100;
s.t. c5: min(y, sin(x*y), (if x < 2 then 1.5 else 0.5))*(x*y) <= 100;
s.t. c6: ((if x < 2 then 1.5 else 0.5) + x*y + sin(x*y))*z <= 100;
s.t. c7: sin((if x < 2 then 1.5 else 0.5) + x*y + sin(x*y))*x <= 100;

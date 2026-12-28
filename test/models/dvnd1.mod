# Functions whose nonlinear part has no derivatives (floor, ceil)
# over defined variables that only they use (AMPL's classes c1 and o1):
# solvers2 pfgh_read added the gradient of such a defined variable to
# the gradient or Jacobian row of the function, without a message.  c1
# has two such terms, one over a defined variable of another one (e2
# of e); c3, which has a part with derivatives, was right.
var x := 1.7; var y := 0.4; var z := 0.15;
var e = x*z + y;
var e2 = e*e;
var f = sin(x) + y*z;
var g = x*y*z;
var d = x*y + z;
minimize o: floor(d*y) + x;
s.t. c1: ceil(e2*x) + 2*floor(e*z) + y <= 100;
s.t. c2: ceil(f*x) + z <= 100;
s.t. c3: floor(g*y) + x^2 <= 100;

# if conditions that record no operation (a variable, a defined
# variable, a number), with nothing before the if in its expression;
# in c5 such an if is the condition of another if, in c6 it is read
# without derivatives (in floor) before a max.  solvers2 pfgh_read
# chained the operations that follow it back to a null pointer, and
# the Hessian routines crashed.  AMPL may fold the constant conditions
# (c2, c3); the NL file keeps them, as files of other writers may.
var x := 0.9; var y := 2.1; var z := 1.3;
var d = z*z;
minimize o: (if z then x*z else sin(x*y))*y;
s.t. c1: (if d then x*z else sin(x*y))*y <= 100;
s.t. c2: (if 1 then x else sin(y)) + sin(x*y) <= 100;
s.t. c3: (if 0 then x*z else sin(x*y))*y <= 100;
s.t. c4: (if z then x else y)*y <= 100;
s.t. c5: (if (if z then 1.5 else 0.5) < 1 then x*z else sin(x*y))*y <= 100;
s.t. c6: floor(if z then x else y) + max(x*y, sin(x)) <= 100;
s.t. c7: d*x <= 100;

# if conditions that record no operation (a variable, a defined
# variable, a number), in an if read without derivatives (in floor,
# ceil) after a part with derivatives: solvers2 pfgh_read recorded the
# if among the operations that the derivative passes visit, and the
# Hessian routines ended the program ("bad *o = 49" or "169"); with the
# defined variable e, which two constraints use, pfgh_read itself did
# ("in heswork").  AMPL may fold or rewrite the conditions; the NL file
# keeps them as they stand, as files of other writers may.
var x := 1.7; var y := 0.8; var z := 1.3;
var e = (x + 3)*floor(if z then x else y);
var d = z*z;
minimize o: (x + 3)*floor(if z then x else y);
s.t. c1: x*y*ceil(if d then x else y) <= 100;
s.t. c2: sin(x)*floor(if 1 then 1.5 else y) <= 100;
s.t. c3: (x + 3)*floor(x + (if z then 0.5 else y)) <= 100;
s.t. c4: sin(e)*y <= 100;
s.t. c5: e*z <= 100;

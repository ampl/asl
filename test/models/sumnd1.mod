# a sum of three or more terms, some computed without derivatives (floor,
# ceil, 3*floor), where its second derivatives matter: times a variable,
# in a defined variable used nonlinearly by two constraints, in a max.
# solvers2 pfgh_read took those terms for results with derivatives, and
# the Hessian routines read and changed the cells that follow them.
var x := 1.3; var y := 2.1; var z := 0.7;
var d = floor(y) + sin(x) + x*y;
minimize o: (floor(y) + sin(x) + x*y)*z;
s.t. c1: (x*z + floor(x) + 3*floor(y) + y*y)*x <= 100;
s.t. c2: (floor(x) + ceil(y) + x*y)*z <= 100;
s.t. c3: d*z <= 100;
s.t. c4: d*d <= 100;
s.t. c5: max(floor(x) + sin(y) + y*z, x*x) <= 100;
s.t. c6: (sin(x) + x*y + floor(y))*z <= 100;

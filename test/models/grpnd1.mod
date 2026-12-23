# floor, ceil and not over a sum, a difference or a defined variable,
# as a term of an objective or a constraint: alone, times a number,
# subtracted, under abs or sin, and floor over sin of a sum.  solvers2
# pfgh_read made such a term a group whose functions include floor,
# ceil or not (unary operations, as abs is), and then stopped:  bad
# e->op = 13 in ewalkg (14 for ceil, 34 for not).  d is shared by c2
# and c3.  c8 has not as a term; AMPL may not accept that, but files
# of other writers may hold it.
var x := 1.7; var y := 0.4; var z := 0.15;
var d = x*y + z;
minimize o: floor(x + y) + sin(x*z);
s.t. c1: ceil(x - y) + x*y <= 100;
s.t. c2: floor(d) + d*z <= 100;
s.t. c3: 2*floor(x + 2*y) + d^2 <= 100;
s.t. c4: x*z - ceil(y + z) <= 100;
s.t. c5: abs(floor(x + z)) + x*y <= 100;
s.t. c6: sin(floor(y + z)) + y*z <= 100;
s.t. c7: floor(sin(x + y)) + y*z <= 100;
s.t. c8: (not (x + y)) + x*y <= 100;

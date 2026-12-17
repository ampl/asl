# Terms without derivatives (floor, or a min/max whose operands have none)
# added at the top level of a quadratic function, which hvcomp jumps over:
# their degree must come from the term (nonlinear), not from what its
# result slot held.  o and c2 are decided before that jump is reached.
var x := 1.3; var y := 2.1;
minimize o: x*y + max(0.5, floor(x));
s.t. c1: y*y + min(5, floor(y)) <= 30;
s.t. c2: x + min(5, floor(y)) <= 30;
s.t. c3: y*y + floor(y) <= 30;
s.t. c4: y*y + 3*floor(y) + x*x <= 30;
s.t. c5: y^2 + min(5, floor(y)) <= 30;
s.t. c6: x*y + max(x, 2*y) <= 30;
s.t. c7: x*y + max(x*x, floor(y), 2) <= 30;

# Objective replacement (ASL_obj_replace_ineq) where the variable and
# the constraint that go away are not the last ones: the variables and
# constraints after them move up, and the caller needs the maps.  The
# second objective stays as it is.

var x >= 0.5, <= 2.5, := 1.3;
var t := 3;         # appears only in the objective o and in epi
var y >= 0.5, <= 2.5, := 0.7;
var w >= 0, <= 5, := 1.5;

minimize o: 3*t + 1.5;
minimize o2: x*y + w;

s.t. first: x*y + w >= 0.1;
s.t. epi: 2*t >= x^2 + x*y - log(y) + w;
s.t. last: x + y + w <= 9;
s.t. lin2: x - w >= -8;

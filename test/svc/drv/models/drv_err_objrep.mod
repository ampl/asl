# Objective replacement (ASL_obj_replace_ineq) with an evaluation error
# at the start point in a constraint that the replacement keeps: log at
# 0 in cval.  The objective o, after the replacement a function of x
# and y, and the removed constraint epi are defined there.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0, <= 2.5, := 0;
var t := 3;         # appears only in the objective o and in epi

minimize o: 2*t;

s.t. epi: t >= x^2 + x*y;
s.t. cval: log(y) + x*y <= 4;

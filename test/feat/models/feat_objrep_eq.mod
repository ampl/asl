# As feat_objrep with an equality (ASL_obj_replace_eq) and a maximized
# objective.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var u := -1;        # appears only in the objective and in def

maximize o: -3*u;

s.t. other: x*y >= 0.2;
s.t. def: u = exp(x - y) + x^2;

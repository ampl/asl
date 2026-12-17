# An objective that is a single variable bounded by one constraint (the
# epigraph form): ASL_obj_replace_ineq lets the reader replace the
# objective by the constraint's expression and drop the variable and the
# constraint.  Starting values and bounds keep the expressions defined.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var t := 3;         # appears only in the objective and in epi

minimize o: 2*t;

s.t. epi: t >= x^2 + x*y - log(y);
s.t. other: x + y <= 4;

# A quadratic term followed by a term that is not quadratic: nqpcheck and
# mqpcheckv must return -1 for the objective and for the constraint
# (degree_ASL 3), whatever the order of the terms (see feat_qpnl2).

var x >= 0.1, <= 5, := 2.3;
var y >= 0.1, <= 5, := 0.7;

minimize o: x*y + sin(y);

s.t. c: x*y + exp(x) <= 100;

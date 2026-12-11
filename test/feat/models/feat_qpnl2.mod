# A term that is not quadratic followed by a quadratic term: nqpcheck and
# mqpcheckv must return -1 for the objective and for the constraint
# (degree_ASL 3), whatever the order of the terms (see feat_qpnl1).

var x >= 0.1, <= 5, := 2.3;
var y >= 0.1, <= 5, := 0.7;

minimize o: sin(y) + x*y;

s.t. c: exp(x) + x*y <= 100;

# A power with a constant base in a constraint (see drv_cpow_obj):
# values with want_deriv = 0 after derivatives at the same point must
# not leave the Jacobian or the row's gradient there 0.

var x >= -4, <= 4, := 1;
var y >= -4, <= 4, := 1;

minimize o: y;

s.t. c0: 2^x + y <= 10;
s.t. c1: y^2 <= 10;

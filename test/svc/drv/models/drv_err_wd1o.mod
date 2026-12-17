# As drv_err_wd1, with the variable used by one of two objectives (an
# NL "o1" variable): only that objective reports the error.

var x >= 0, <= 4, := 1;
var y >= 0, <= 4, := 0;

var d = sqrt(y);

minimize o0: x^2 + y^2;
minimize o1: d*x + x^2;

s.t. c0: x*y <= 3;

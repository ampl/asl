# A defined variable with a linear and a nonlinear part (a heat duty
# or a load) bounded by a row of its own and used in products by
# another row: AMPL writes its nonlinear part as one defined variable,
# the row as that variable alone, and the variable with its linear part
# as a second defined variable whose expression is the first.

var x >= 0.2, <= 1.5, := 0.5;
var y >= 0.2, <= 1.5, := 0.7;
var w >= 0.5, <= 2, := 1.1;

var duty = x + x*y;

minimize o: w^2 + y^2;

s.t. cap: duty <= 20;
s.t. use: duty*w <= 20;

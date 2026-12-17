# A product with a factor that is 1 for one value of a parameter, as in a
# semi-infinite program sampled at t = 0 (CUTE oet2): with presolve 0
# AMPL folds x*exp(y*t) to x and writes the nonlinear part of the
# function as the bare variable, with linear coefficient 0.  The
# derivative of that variable is 1 (the solvers fg and fgh readers gave
# 0).  Bare variables in the objective, in a constraint, an integer one,
# and the negated variable and a bare shared defined variable, which the
# readers already handled.

param t := 0;

var x >= 0.2, <= 1.5, := 0.5;
var y >= 0.2, <= 1.5, := 0.7;
var u >= 0.5, <= 2, := 1.1;
var k integer >= 0, <= 5, := 2;

var d = x*y + sin(u);

minimize o: u + x*exp(y*t);

s.t. bare: u + x*exp(y*t) >= 0.1;           # nonlinear part x
s.t. neg: u - x*exp(y*t) >= -2;             # nonlinear part -x
s.t. bint: x + k*exp(y*t) <= 9;             # nonlinear part k
s.t. dvar: d <= 5;                          # nonlinear part d
s.t. use: d*u + y^2 + x*y <= 20;

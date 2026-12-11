# Integer and binary variables in every class of the variable ordering:
# nonlinear in objective and constraints, in constraints only, in the
# objective only, and linear.

var xb >= 0.5, <= 2.5, := 1.3;           # continuous, objective and constraint
var ib integer >= 0, <= 5, := 2;         # integer, objective and constraint
var xc >= 0.5, <= 2.5, := 0.7;           # continuous, constraint only
var ic integer >= 0, <= 5, := 3;         # integer, constraint only
var xo >= 0.5, <= 2.5, := 1.9;           # continuous, objective only
var io integer >= 0, <= 5, := 1;         # integer, objective only
var xl >= 0, <= 4, := 0.5;               # continuous, linear
var bl binary := 1;                      # binary, linear
var il integer >= 0, <= 9, := 4;         # integer, linear

minimize o: xb^2*ib + exp(xo)*io^2 + ib^3 + xl + 2*bl + 3*il;

s.t. c1: xb*ic^2 + sin(xc)*ib + xl <= 100;
s.t. c2: xc^2 + ic*xc + bl + il >= -100;
s.t. c3: xl + bl + il + xb <= 50;

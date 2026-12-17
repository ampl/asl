# Linear forms repeated with different scales and shifts inside
# nonlinear functions (a load x + y in correlations written by hand:
# exp(2*(x + y)), (x + y)^2, log(3*x + 3*y + 1), -(x + y) under sin),
# as partially separable readers find and share them (linear
# arguments, their scaled and shifted copies), in the objective, in
# constraints, under min and max and in a defined variable.

set K := 1..4;

var x >= 0.1, <= 2, := 0.6;
var y >= 0.1, <= 2, := 0.4;
var z {K} >= 0.1, <= 2, := 0.5;

var load = 2*x + 2*y + 0.1;

minimize o: exp(0.5*(x + y)) + (x + y)^2 + log(3*x + 3*y + 1)
    + sin(-(x + y)) + sum {k in K} (z[k] - 0.1*k*(x + y))^2
    + load*z[1];

s.t. c1: (2*x + 2*y)^3 + z[2]^2 <= 40;
s.t. c2: max(x + y, 0.5*z[3]) + (-x - y + 1)^2 <= 5;
s.t. c3 {k in K}: (k*x + k*y - z[k])^2 + atan(x + y + k) <= 30;
s.t. c4: load^2 - sqrt(4*x + 4*y + 1) >= -10;
s.t. c5: min(3*(x + y), z[4] + 1) * z[1] <= 8;

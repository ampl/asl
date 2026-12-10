# Every kind of constraint and of variable bound, nonlinear and linear.

var x >= 0.5, <= 2.5, := 1.3;   # both bounds
var y >= 0.5, := 0.7;           # lower bound only
var z <= 2.5, := 1.9;           # upper bound only
var u := 0.3;                   # free
var w >= 1.1, <= 1.1, := 1.1;   # fixed (presolve is off)
var t >= 0, := 2;               # used linearly only

minimize o: x*y + exp(z - u) + w^2 + t;

s.t. n_range: 1 <= x*z + u <= 10;
s.t. n_eq:    y^2 + w*x = 1.92;
s.t. n_le:    sin(u)*x <= 5;
s.t. n_ge:    z^3 - y >= -5;
s.t. n_free:  -Infinity <= x*u*z <= Infinity;

s.t. l_range: -3 <= x + y - t <= 8;
s.t. l_eq:    u + 2*z + t = 6.1;
s.t. l_le:    x - z + t <= 9;
s.t. l_ge:    y + w + t >= -1;
s.t. l_free:  -Infinity <= x + t <= Infinity;

# Several objectives: a maximized nonlinear one, a minimized one with a
# constant term, a linear one with a constant, a constant one.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

maximize profit: x*y - z^2 + 4.5;
minimize cost:   exp(x) + y*z + 2*x - 7.25;
maximize lin:    3*x - 2*y + z + 1.5;
minimize const:  42;

s.t. c1: x^2 + y^2 + z^2 <= 100;
s.t. c2: x + y + z >= 1;

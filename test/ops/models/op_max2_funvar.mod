# max(variable, .) in a funnel: one context (funvar).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var u {1..3} >= 0.5, <= 2.5, := 1.2;

var d = x*z + max(x, y*z);

minimize o: sum {i in 1..3} d^2*u[i];

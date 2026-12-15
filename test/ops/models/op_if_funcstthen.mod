# if . then . else constant, then taken: one context (funcstthen).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var u {1..4} >= 0.5, <= 2.5, := 1.2;

var d = (if x > y then x*y else 1.5) + x*z;

minimize o: d^2*u[1] + exp(d)*u[2];

s.t. c1: sin(d)*u[3] + d^3 <= 100;
s.t. c2: d*u[4]^2 + u[1]*u[2] <= 100;

# As dvif, with the derivative-free part a floor of an if.
var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = 2*x + floor(0.5*(if x < y then 1 else 3));

minimize o: d^2*z + y^2;

s.t. c: d*y + x*z <= 100;

# round(., 1): one context (term).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: round(3*x, 1) + y^2*z;

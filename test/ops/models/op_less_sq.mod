# ((.) less (.)): one context (sq).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: ((x) less (1.5))^2 + x*y;

s.t. c: ((1.5) less (y))^2 + y*z <= 100;

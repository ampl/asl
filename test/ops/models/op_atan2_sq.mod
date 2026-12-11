# atan2(., .): one context (sq).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: atan2(x, 1.5)^2 + x*y;

s.t. c: atan2(1.5, y)^2 + y*z <= 100;

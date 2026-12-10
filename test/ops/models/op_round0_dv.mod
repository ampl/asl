# round(.): one context (dv).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = round(3*x);

minimize o: d*y^2 + z;

s.t. c: d + z*x <= 100;

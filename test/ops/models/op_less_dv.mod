# ((.) less (.)): one context (dv).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = ((x) less (y));

minimize o: d^2 + z;

s.t. c: d + z*x <= 100;

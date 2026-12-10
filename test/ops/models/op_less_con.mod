# ((.) less (.)): one context (con).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: x + y + z;

s.t. c: ((x) less (y)) + z^2 <= 100;

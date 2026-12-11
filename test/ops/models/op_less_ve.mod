# ((.) less (.)): one context (ve).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: ((x) less (y*y));

s.t. c: ((z) less (x*y)) <= 100;

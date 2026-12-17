# <<breakpoints; slopes>> defined variable: one context (dv).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = x*y;

var e = y^2 + z;

minimize o: <<1; -1, 1>> d + z*<<0.8; -1, 2>> e;

s.t. c: <<1.5; 2, -1>> d + y*z <= 100;

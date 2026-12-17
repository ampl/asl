# <<breakpoints; slopes>> .: one context (plterm).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = <<2.2; 0.5, 1.5>> x + y;

minimize o: sin(z*<<2.2; 1, 2>> x) + y*<<1; -1, 1>> z + d^2;

s.t. c: y*<<1.6, 2.3; 2, -1, 3>> x + d*z <= 100;

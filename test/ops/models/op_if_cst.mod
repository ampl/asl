# if . then constant else constant: one context (cst).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = (if y >= 1.6 then 2 else 3)*z + x;

minimize o: y*z + (if x >= 1.6 then 1 else 2)*y + d*x;

s.t. c: (if x >= 1 then x else 1)*y + y*z <= 30;

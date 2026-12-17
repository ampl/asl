# if on an affine defined variable: one context (dvaffine).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var L = x + y + 1.5;

minimize o: (if L >= 3 then 10*L else 20*L) + z^2;

s.t. c: (if L <= 3.2 then L*z else 2*z) <= 100;

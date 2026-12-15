# if on affine defined variables, linelim 0: one context (dvaffine2).

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

option linelim 0;

var L = x + y + 1.5;
var K = 2*L + z + 0.5;

minimize o: K + (if K >= 9 then 10*K else 20*K) + z^2;

s.t. c: (if K <= 9.2 then K*z else 2*z) + L <= 100;

# As op_plterm_dvzero, but gap vanishes to the number 0.1, which the
# reader once took for a variable index (read outside arrays).
# linelim 0: one context (dvconst).

option linelim 0;

var x >= 0.2, <= 3, := 1.2;
var buy >= 0, <= 2, := 0.9;
var sell >= 0, <= 2, := 0.4;

var net = buy - sell;
var gap = net - buy + sell + 0.1;

minimize o: <<0; -1, 2>> gap + (x + <<0; -1, 2>> gap)^2 + buy*sell;

s.t. c1: <<0.05; 1, 3>> gap + x*buy <= 10;
s.t. c2: x*(<<0.05; 1, 3>> gap + buy) <= 10;

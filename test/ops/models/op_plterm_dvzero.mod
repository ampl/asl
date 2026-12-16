# <<breakpoints; slopes>> of a linear defined variable that vanishes:
# gap = net - buy + sell with net = buy - sell is identically 0, so the
# reader replaces the argument by the number 0.  The term must then have
# no derivative: at top level (objective), inside a square (objective)
# and inside a product (constraint).  linelim 0: one context (dvzero).

option linelim 0;

var x >= 0.2, <= 3, := 1.2;
var buy >= 0, <= 2, := 0.9;
var sell >= 0, <= 2, := 0.4;

var net = buy - sell;
var gap = net - buy + sell;

minimize o: <<0; -1, 2>> gap + (x + <<0; -1, 2>> gap)^2 + buy*sell;

s.t. c1: <<0.05; 1, 3>> gap + x*buy <= 10;
s.t. c2: x*(<<0.05; 1, 3>> gap + buy) <= 10;

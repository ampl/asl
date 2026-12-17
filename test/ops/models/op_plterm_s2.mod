# <<breakpoints; slopes>> .: one context (plterm).

# Shifted copy of op_plterm:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_fixtures.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = sin(pad) + cos(pad) +
    <<2.2; 0.5, 1.5>> x + y;

minimize o: sin(pad) + cos(pad) +
    sin(z*<<2.2; 1, 2>> x) + y*<<1; -1, 1>> z + d^2;

s.t. c: sin(pad) + cos(pad) +
    y*<<1.6, 2.3; 2, -1, 3>> x + d*z <= 100;

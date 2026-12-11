# ((.) less (.)): one context (sq).

# Shifted copy of op_less_sq:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_fixtures.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: sin(pad) + cos(pad) +
    ((x) less (1.5))^2 + x*y;

s.t. c: sin(pad) + cos(pad) +
    ((1.5) less (y))^2 + y*z <= 100;

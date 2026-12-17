# ((.) less (.)): one context (vc).

# Shifted copy of op_less_vc:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_fixtures.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: sin(pad) + cos(pad) +
    ((x) less (0.8)) + y*z;

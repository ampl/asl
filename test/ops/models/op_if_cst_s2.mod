# if . then constant else constant: one context (cst).

# Shifted copy of op_if_cst:
# sin(pad) + cos(pad) in front of every function body (see SHIFTED in
# gen_fixtures.py).
var pad >= 0.5, <= 2.5, := 1.1;

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = sin(pad) + cos(pad) +
    (if y >= 1.6 then 2 else 3)*z + x;

minimize o: sin(pad) + cos(pad) +
    y*z + (if x >= 1.6 then 1 else 2)*y + d*x;

s.t. c: sin(pad) + cos(pad) +
    (if x >= 1 then x else 1)*y + y*z <= 30;

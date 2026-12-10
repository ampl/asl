# Special ordered sets: one of type 1 and one of type 2 given by the
# suffixes .sosno and .ref, priorities by .priority, and a nonconvex
# piecewise-linear term that AMPL turns into a type 2 set (suffixes .sos
# and .sosref, with constraints and variables of its own).

suffix sosno IN;
suffix ref IN;
suffix priority integer IN;

var y{1..3} >= 0, <= 1;
var w{1..4} >= 0, <= 1;
var n integer >= 0, <= 5;
var x >= -2, <= 3;

minimize cost: sum{i in 1..3} i*y[i] - sum{j in 1..4} w[j] + n
    + <<0, 1; -1, 2, -1>> x;       # slopes -1, 2, -1: nonconvex

s.t. one: sum{i in 1..3} y[i] >= 0.5;
s.t. conv: sum{j in 1..4} w[j] = 1;
s.t. link: x + n >= 1;

let {i in 1..3} y[i].sosno := 1;      # type 1 (positive number)
let {i in 1..3} y[i].ref := i;
let {j in 1..4} w[j].sosno := -2;     # type 2 (negative number)
let {j in 1..4} w[j].ref := 10*j;
let n.priority := 4;  let y[2].priority := 9;

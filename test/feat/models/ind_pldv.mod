# Piecewise-linear costs of linear defined variables (a flow sum or a
# load with a constant term, kept as defined variables by linelim 0),
# and a defined variable whose expression is another defined variable.

option linelim 0;

var x >= 0.2, <= 3, := 1.2;
var y >= 0.2, <= 3, := 0.7;
var z >= 0.2, <= 3, := 1.6;

var flow = x + 2*y + 0.5;
var load = 3*z - y;
var w = x^2*y;
var w2 = w;

minimize o: <<2; 0.5, 2>> flow + <<1; -1, 1.5>> load + w2*x + w^2;

s.t. c1: <<3; 1, 2.5>> flow + z^2 <= 30;
s.t. c2: w2*z - <<1; 0.5, 1>> load >= -20;
s.t. c3: flow*load <= 60;

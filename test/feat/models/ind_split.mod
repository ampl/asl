# Large defined variables (sums of many nonlinear terms, as balances
# over many units), with a linear part of one variable or of several,
# used nonlinearly by several constraints and the objective, and a
# function of a long sum of products (13 and more variables).

set I := 1..14;

var x {i in I} >= 0.2, <= 1.5, := 0.4 + 0.05*i;
var w >= 0.5, <= 2, := 1.1;
var v >= 0.5, <= 2, := 0.9;

var z1 = x[5] + sum {i in 1..4} x[i]^2;
var z2 = 2*x[6] - x[7] + sum {i in 8..12} x[i]*x[i+1];
var z3 = sum {i in 1..13} x[i]*x[i+1];

minimize o: z1^2 + z2*w + sin(z3) + v^2;

s.t. c1: z1^2 + z2 <= 20;
s.t. c2: z1*w - z2*v >= -20;
s.t. c3: exp(0.1*z3) + z1*z2 <= 50;
s.t. c4: log(z2 + 1) + w*v <= 30;

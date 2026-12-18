# PL: piecewise-linear terms of linear defined variables (the pattern
# of the ind_pldv fixture), as nonlinear terms of the NL file.
# linelim 0 keeps the linear defined variables flow[i] and load[i];
# pl_linearize 0 writes the piecewise-linear terms as such instead of
# extra variables.
# Sizes: N = 1e3, 1e4.

option linelim 0, pl_linearize 0;

param N integer > 0 default 10000;

var x{1..N+2} >= 0.2, <= 3, := 1.2;

var flow{i in 1..N} = x[i] + 2*x[i+1] + 0.5;
var load{i in 1..N} = 3*x[i+2] - x[i+1];

minimize o: sum{i in 1..N}
	(<<2; 0.5, 2>> flow[i] + <<1; -1, 1.5>> load[i]);

s.t. c1{i in 1..N}: <<3; 1, 2.5>> flow[i] + x[i+2]^2 <= 30;
s.t. c2{i in 1..N}: flow[i]*load[i] - <<1; 0.5, 1>> load[i] <= 60;

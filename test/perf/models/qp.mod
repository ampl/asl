# QP: a quadratic objective with a banded Hessian, bandwidth B = 10,
# and sparse linear constraints.  Stresses sphes and hvcomp on a pure
# quadratic (no other nonlinear functions).
# Sizes: N = 1e3, 1e4.

param N integer > 0 default 20000;
param B integer > 0 default 10;		# bandwidth

var x{1..N+B} >= -1, <= 1, := 0.1;

minimize o: sum{i in 1..N, k in 0..B} x[i]*x[i+k]/(1 + k);

# one row per ten variables
s.t. c{i in 1..N by 10}: sum{k in 0..9} x[i+k] >= -5;

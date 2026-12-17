# M1: many small nonlinear ranges, one group each.
# Constraint i: exp(x[i] - x[i+1]) + (x[i+2]*x[i+3])^2, four variables.
# Stresses per-row overhead of the readers and of hvcomp/sphes on many
# tiny ranges.  Sizes: N = 1e3, 1e4, 1e5 (N = 1e5: 14 MB NL file).

param N integer > 0 default 50000;

var x{1..N+3} >= -1, <= 1, := 0.1;

minimize o: sum{i in 1..N} x[i]^2;

s.t. c{i in 1..N}: exp(x[i] - x[i+1]) + (x[i+2]*x[i+3])^2 <= 10;

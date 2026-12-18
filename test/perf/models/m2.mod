# M2: ranges of dimension K = 16, above the default ihd_limit (12).
# Constraint i: sin of a product of K factors (1 + x[i+k]).  With
# ihd_limit 12 (the default) hvcomp gets no stored Hessians for the
# ranges; with ihd_limit 100 (env ASLPERF_IHD=100) it does.
# Sizes: N = 2e3, 2e4.

param N integer > 0 default 10000;
param K integer > 0 default 16;		# variables per range

var x{1..N+K} >= -1, <= 1, := 0.1;

minimize o: sum{i in 1..N} x[i]^2;

s.t. c{i in 1..N}: sin(prod{k in 0..K-1} (1 + x[i+k])) <= 10;

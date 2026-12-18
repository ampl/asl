# M3: many elements per constraint, grouped by a common argument.
# Constraint i: K = 100 terms sin(k*x[i] + x[i+1]*x[i+2]), each in the
# same three variables: large expression trees on small ranges.
# Sizes: N = 400, 4000.

param N integer > 0 default 2000;
param K integer > 0 default 100;	# terms per constraint

var x{1..N+2} >= -1, <= 1, := 0.1;

minimize o: sum{i in 1..N} x[i]^2;

s.t. c{i in 1..N}:
	sum{k in 1..K} sin(k*x[i] + x[i+1]*x[i+2]) <= 10;

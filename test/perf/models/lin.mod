# LIN: linear-heavy rows with few nonlinear terms.
# Every row has L = 20 linear terms; every tenth row also an exp term in
# two variables.  Stresses the linear parts of conval and jacval and the
# Jacobian (N*L nonzeros) next to small nonlinear work.
# Sizes: N = 1e4, 1e5 rows.

param N integer > 0 default 30000;	# rows
param L integer > 0 default 20;		# linear terms per row

var x{1..N+L} >= -1, <= 1, := 0.1;

minimize o: sum{i in 1..N+L} (1 + i mod 3)*x[i];

# linear rows
s.t. lin{i in 1..N: i mod 10 > 0}:
	sum{k in 0..L-1} (1 + k mod 5)*x[i+k] <= 10;

# the same with a nonlinear term
s.t. nl{i in 1..N: i mod 10 = 0}:
	sum{k in 0..L-1} (1 + k mod 5)*x[i+k] + exp(x[i]*x[i+1]) <= 10;

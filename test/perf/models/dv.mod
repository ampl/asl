# DV: chains of defined variables used in several functions.
# Block b holds a chain of K defined variables, v[b,k] built from
# v[b,k-1] and the variables x[b+k]; neighbouring blocks share
# variables.  The end of each chain appears in two constraints and its
# middle in the objective, so the chains are common expressions shared
# between functions (Hessian funnels).  Each function depends on about
# K variables, so work and memory grow linearly with N.
# Sizes: N = 1e3, 1e4, 1e5.

param N integer > 0 default 8000;	# blocks
param K integer > 1 default 8;		# chain length

var x{1..N+K} >= -1, <= 1, := 0.1;

# the start of each chain, then one stage per k
var v{b in 1..N, k in 1..K} =
	if k = 1 then x[b]^2
	else 0.5*sin(v[b,k-1]) + x[b+k]*v[b,k-1] + 0.1*x[b+k]^2;

minimize o: sum{b in 1..N} (v[b,K div 2] - 0.2)^2;

s.t. c1{b in 1..N}: v[b,K] + x[b] <= 10;
s.t. c2{b in 2..N}: v[b,K]*v[b-1,K] - x[b+1] <= 10;

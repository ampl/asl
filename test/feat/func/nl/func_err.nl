g3 0 1 0	# problem func_err
 3 1 3 0 0	# vars, constraints, objectives, ranges, eqns
 1 3	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 2 3 2	# nonlinear vars in constraints, objectives, both
 0 4 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 3 7	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 0 0 0 0 0	# common exprs: b,c,o,c1,o1
F0 1 -1 fval
F1 1 -1 fder
F2 1 -1 fhes
F3 1 -1 xexpy
b
0 -2 2
0 -2 2
0 -2 2
x3
0 -1
1 0
2 0
r
1 100
C0
f3 2
v0
v1
O0 0
f0 1
v0
O1 0
o0
f1 1
v1
o5
v2
n2
O2 0
o0
f2 1
v2
o2
v0
v1
k2
1
2
J0 3
0 0
1 0
2 1
G0 2
0 0
1 1
G1 2
1 0
2 0
G2 3
0 0
1 0
2 0

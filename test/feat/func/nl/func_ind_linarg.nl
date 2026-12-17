g3 0 1 0	# problem func_ind_linarg
 3 2 1 0 0	# vars, constraints, objectives, ranges, eqns
 2 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 2 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 6 3	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 1 0 0 0 0	# common exprs: b,c,o,c1,o1
F0 1 -1 xexpy
F1 1 -1 quad3
b
0 0.2 2
0 0.2 2
0 0.2 2
x3
0 0.7
1 0.5
2 0.9
r
1 60
1 60
V3 0 0
f1 3
o54
3
v0
v1
n1
v2
o0
o2
n3
v0
o2
n3
v1
C0
o2
v3
v2
C1
o0
v3
f0 2
o54
3
v0
v1
n0.5
o16
o0
v0
v1
O0 0
o54
3
v3
f0 2
o0
v0
v1
o2
n-0.5
o0
v0
v1
f0 2
o0
o2
n2
v0
o2
n2
v1
o16
v2
k2
2
4
J0 3
0 0
1 0
2 0
J1 3
0 0
1 0
2 0
G0 3
0 0
1 0
2 0

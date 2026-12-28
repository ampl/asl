g3 0 1 0	# problem dvnd1
 3 3 1 0 0	# vars, constraints, objectives, ranges, eqns
 3 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 9 3	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 0 0 0 4 1	# common exprs: b,c,o,c1,o1
b
3
3
3
x3
0 1.7
1 0.4
2 0.15
r
1 100
1 100
1 100
V3 1 1
1 1
o2
v0
v2
V4 0 1
o2
v3
v3
C0
o0
o14
o2
v4
v0
o2
n2
o13
o2
v3
v2
V5 0 2
o0
o41
v0
o2
v1
v2
C1
o14
o2
v5
v0
V6 0 3
o2
o2
v0
v1
v2
C2
o0
o13
o2
v6
v1
o5
v0
n2
V7 1 4
2 1
o2
v0
v1
O0 0
o13
o2
v7
v1
k2
3
6
J0 3
0 0
1 1
2 0
J1 3
0 0
1 0
2 1
J2 3
0 0
1 0
2 0
G0 3
0 1
1 0
2 0

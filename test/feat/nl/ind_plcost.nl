g3 0 1 0	# problem ind_plcost
 3 3 1 0 0	# vars, constraints, objectives, ranges, eqns
 3 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 8 3	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 0 0 0 3 2	# common exprs: b,c,o,c1,o1
b
0 0.2 3
0 0.2 3
0 0.2 3
x3
0 1.2
1 0.7
2 1.6
r
1 10
2 -10
1 20
V3 2 1
0 2
1 -1
n0
C0
o0
o64
2
n1
n0
n3
v3
o5
v1
n2
V4 1 2
2 3
n0.25
C1
o1
o64
2
n1
n4
n2
v4
o2
v0
v1
V5 3 3
0 1
1 1
2 1
n0
C2
o64
2
n2
n1.5
n0.5
v5
V6 2 4
0 1
1 2
n0.5
V7 2 4
0 1
2 1
n0
O0 0
o54
4
o64
2
n0.5
n2.5
n3
v7
o64
2
n-1
n1
n2
v6
o5
v0
n2
o2
v1
v2
k2
3
6
J0 2
0 0
1 0
J1 3
0 0
1 0
2 0
J2 3
0 1
1 0
2 0
G0 3
0 0
1 0
2 0

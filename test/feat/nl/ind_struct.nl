g3 0 1 0	# problem ind_struct
 5 4 2 0 1	# vars, constraints, objectives, ranges, eqns
 3 2	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 14 9	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 3 0 0 0 1	# common exprs: b,c,o,c1,o1
b
0 0.5 2
0 0.5 2
0 0.5 2
0 0 5
0 0 5
x5
0 1.2
1 0.8
2 1.5
3 1
4 2
r
1 20
2 0.1
1 2
4 5
V5 0 0
o0
o2
o5
v0
n2
v1
o44
o2
n0.3
v2
V6 0 0
o3
o2
v1
v2
o0
v0
n1
V7 0 0
o43
o0
o2
v0
v2
n1
C0
o54
3
v7
v6
v5
C1
v6
C2
v7
C3
n0
V8 0 5
o54
3
o2
n3
v7
o2
n2
v6
v5
O0 0
v8
O1 0
o2
v5
v6
k4
4
7
11
12
J0 5
0 0
1 0
2 0
3 2
4 1
J1 3
0 0
1 0
2 0
J2 2
0 0
2 0
J3 4
0 1
1 1
2 1
4 1
G0 5
0 0
1 0
2 0
3 3
4 0.5
G1 4
0 0
1 0
2 0
4 1

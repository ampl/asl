g3 0 1 0	# problem ind_cancel
 9 5 1 0 0	# vars, constraints, objectives, ranges, eqns
 5 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 9 9 9	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 17 9	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 3 0 0 0 0	# common exprs: b,c,o,c1,o1
b
0 0.1 3
0 0.1 3
0 0.1 3
0 0.1 3
0 0.1 3
0 0.1 3
0 0.5 2
0 0.5 2
0 0.5 2
x9
0 1.2
1 1.2
2 1.2
3 0.9
4 0.9
5 0.9
6 1
7 1
8 1
r
1 2
1 2
1 2
1 1
1 1
V9 2 0
0 1
3 -1
n0
V10 2 0
1 1
4 -1
n0
V11 2 0
2 1
5 -1
n0
C0
o2
v9
v6
C1
o2
v10
v7
C2
o2
v11
v8
C3
o5
o1
v10
v9
n2
C4
o5
o1
v11
v10
n2
O0 0
o54
9
o2
v6
v0
o2
n10
o43
o0
o5
o0
o1
v9
v0
v3
n2
n1
o2
v0
o44
o2
n0.1
o0
o1
o0
v9
v3
v0
n1
o2
v7
v1
o2
n10
o43
o0
o5
o0
o1
v10
v1
v4
n2
n1
o2
v1
o44
o2
n0.1
o0
o1
o0
v10
v4
v1
n1
o2
v8
v2
o2
n10
o43
o0
o5
o0
o1
v11
v2
v5
n2
n1
o2
v2
o44
o2
n0.1
o0
o1
o0
v11
v5
v2
n1
k8
2
5
7
9
12
14
15
16
J0 3
0 0
3 0
6 0
J1 3
1 0
4 0
7 0
J2 3
2 0
5 0
8 0
J3 4
0 0
1 0
3 0
4 0
J4 4
1 0
2 0
4 0
5 0
G0 9
0 0
1 0
2 0
3 0
4 0
5 0
6 0
7 0
8 0

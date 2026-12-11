g3 0 1 0	# problem feat_net
 5 4 2 0 3	# vars, constraints, objectives, ranges, eqns
 1 2	# nonlinear constraints, objectives
 0 3	# network constraints: nonlinear, linear
 3 5 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 11 9	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 0 0 0 0 0	# common exprs: b,c,o,c1,o1
b
0 0.5 2.5
0 0 5
0 0 5
0 0 5
0 0 5
x5
0 1.3
1 1.5
2 1.5
3 1.5
4 0.5
r
1 100
4 -4
4 0
4 4
C0
o0
o5
v1
n2
o2
v2
v0
C1
n0
C2
n0
C3
n0
O0 0
n0
O1 0
o54
5
o5
v1
n2
o5
v2
n2
o5
v3
n2
o2
v0
o5
v4
n2
o44
v0
k4
1
4
7
9
J0 3
0 0
1 0
2 0
J1 3
1 -1
2 -1
4 -1
J2 2
1 1
3 -1
J3 3
2 1
3 1
4 0.9
G0 4
1 4
2 5
3 6
4 2
G1 5
0 0
1 0
2 0
3 0
4 0

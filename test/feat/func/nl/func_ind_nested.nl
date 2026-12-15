g3 0 1 0	# problem func_ind_nested
 4 4 1 0 0	# vars, constraints, objectives, ranges, eqns
 4 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 4 4 4	# nonlinear vars in constraints, objectives, both
 0 2 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 16 4	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 5 0 0 0 0	# common exprs: b,c,o,c1,o1
F0 1 -1 xexpy
F1 1 -1 quad3
b
0 0.5 2
0 0.5 2
0 0.2 1
0 0.2 1
x4
0 1.1
1 0.8
2 0.6
3 0.4
r
1 40
2 -40
1 60
2 -60
V4 2 0
0 1
1 2
n0.25
V5 1 0
2 1
o0
o2
n0.5
v4
n-0.1
V6 0 0
f0 2
v5
o16
o2
v2
v3
V7 0 0
f1 3
v6
v1
f0 2
v3
o16
o3
v0
n4
V8 0 0
f0 2
o3
v7
n10
o2
n0.1
v4
C0
o0
v7
v6
C1
o1
o2
v7
v2
v4
C2
o0
v8
o2
v5
v3
C3
o2
v6
v8
O0 0
o54
3
v8
o5
v6
n2
f1 3
v0
v2
n0.5
k3
4
8
12
J0 4
0 0
1 0
2 0
3 0
J1 4
0 0
1 0
2 0
3 0
J2 4
0 0
1 0
2 0
3 0
J3 4
0 0
1 1
2 0
3 0
G0 4
0 0
1 0
2 0
3 0

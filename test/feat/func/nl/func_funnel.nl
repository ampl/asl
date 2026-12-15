g3 0 1 0	# problem func_funnel
 3 4 1 0 0	# vars, constraints, objectives, ranges, eqns
 4 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 2 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 12 3	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 3 0 0 0 0	# common exprs: b,c,o,c1,o1
F0 1 -1 xexpy
F1 1 -1 quad3
b
0 0.5 2.5
0 0.5 2.5
0 -1 1
x3
0 1.3
1 0.7
2 0.4
r
1 100
2 -100
1 50
2 -50
V3 0 0
o0
o41
v2
f0 2
o2
v0
v1
o5
v1
n2
V4 0 0
o0
o46
v0
f1 3
v0
o2
v1
v2
o44
v2
V5 0 0
o2
v1
f0 2
o3
n2
v0
o3
v0
v1
C0
o0
v4
o2
v3
v1
C1
o1
v3
o5
v4
n2
C2
o0
v5
o2
v0
v2
C3
o2
v5
v2
O0 0
o54
4
v5
v4
v3
o2
v3
v4
k2
4
8
J0 3
0 0
1 0
2 0
J1 3
0 0
1 0
2 0
J2 3
0 0
1 0
2 0
J3 3
0 0
1 -1
2 0
G0 3
0 0
1 0
2 0

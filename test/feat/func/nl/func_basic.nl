g3 0 1 0	# problem func_basic
 3 3 2 0 0	# vars, constraints, objectives, ranges, eqns
 2 2	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 3 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 9 6	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 1 0 0 0 0	# common exprs: b,c,o,c1,o1
F0 1 -1 xexpy
F1 1 -1 quad3
F2 1 -1 sel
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
2 -100
V3 0 0
f0 2
v0
o3
v1
n2
C0
o54
3
f2 2
h2:sq
o2
v0
v1
f0 2
f2 2
h2:sq
v2
v0
o2
v3
v1
C1
o1
o2
f1 3
v0
v1
v2
v0
o5
v2
n2
C2
n0
O0 0
o54
4
v3
f0 2
v0
v1
f2 2
h4:cube
v2
f1 3
v0
n2.5
v3
O1 0
o0
f1 3
o2
v0
v1
v2
v1
o5
v2
n2
k2
3
6
J0 3
0 0
1 0
2 0
J1 3
0 0
1 0
2 0
J2 3
0 1
1 1
2 1
G0 3
0 0
1 0
2 0
G1 3
0 0
1 0
2 0

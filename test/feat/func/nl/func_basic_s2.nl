g3 0 1 0	# problem func_basic_s2
 4 3 2 0 0	# vars, constraints, objectives, ranges, eqns
 3 2	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 4 4 4	# nonlinear vars in constraints, objectives, both
 0 3 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 12 8	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 1 0 0 0 0	# common exprs: b,c,o,c1,o1
F0 1 -1 xexpy
F1 1 -1 quad3
F2 1 -1 sel
b
0 0.5 2.5
0 0.5 2.5
0 0.5 2.5
0 -1 1
x4
0 1.1
1 1.3
2 0.7
3 0.4
r
1 100
2 -100
2 -100
V4 0 0
o54
3
o41
v0
o46
v0
f0 2
v1
o3
v2
n2
C0
o54
5
o41
v0
o46
v0
f2 2
h2:sq
o2
v1
v2
f0 2
f2 2
h2:sq
v3
v1
o2
v4
v2
C1
o54
4
o41
v0
o46
v0
o2
f1 3
v1
v2
v3
v1
o16
o5
v3
n2
C2
o0
o41
v0
o46
v0
O0 0
o54
6
v4
o41
v0
o46
v0
f0 2
v1
v2
f2 2
h4:cube
v3
f1 3
v1
n2.5
v4
O1 0
o54
4
o41
v0
o46
v0
f1 3
o2
v1
v2
v3
v2
o5
v3
n2
k3
3
6
9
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
1 1
2 1
3 1
G0 4
0 0
1 0
2 0
3 0
G1 4
0 0
1 0
2 0
3 0

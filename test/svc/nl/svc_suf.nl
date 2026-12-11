g3 0 1 0	# problem svc_suf
 6 4 2 0 0 1	# vars, constraints, objectives, ranges, eqns, lcons
 3 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 4 3 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 2 0 0 1 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 12 4	# nonzeros in Jacobian, gradients
 4 4	# max name lengths: constraints, variables
 0 0 0 0 0	# common exprs: b,c,o,c1,o1
S0 3 iv
1 7
3 -3
5 1
S4 3 rv
0 0.25
2 -1e+20
4 3.5e-07
S0 1 priority
1 9
S4 1 ux
3 0.5
S1 2 ic
1 4
3 2
S5 2 rcn
0 1.5
3 -2.25
S1 1 ux
2 -4
S2 1 io
1 5
S3 1 ip
0 11
S7 1 rp
0 2.5
b
0 0 4
0 0 4
0 0 4
0 0 9
0 0 1
0 0 1
x4
0 1
1 1
2 1
3 2
r
2 0.5
2 1
2 1.5
1 7
C0
o2
v0
v3
C1
o2
v1
v3
C2
o2
v2
v3
C3
n0
L0
o20
o28
v0
n1
o23
v3
n3
O0 0
o54
3
o5
v0
n2
o5
v1
n2
o5
v2
n2
O1 1
n0
k5
2
4
5
8
11
J0 3
0 0
3 0
4 1
J1 3
1 0
3 0
4 1
J2 3
2 0
3 0
4 1
J3 3
0 1
1 1
5 1
G0 5
0 0
1 0
2 0
3 1
4 1
G1 2
0 1
5 -1

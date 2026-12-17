g3 0 1 0	# problem svc_lin
 4 3 2 0 0	# vars, constraints, objectives, ranges, eqns
 0 0	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 0 0 0	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 1 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 8 6	# nonzeros in Jacobian, gradients
 6 4	# max name lengths: constraints, variables
 0 0 0 0 0	# common exprs: b,c,o,c1,o1
S0 2 iv
2 2
3 -8
S4 2 rv
1 1.75
3 1e-300
S4 1 ux
0 7.5
S1 1 ic
0 6
S5 2 rcn
1 -1e+10
2 0.375
S5 1 ux
0 2.5
S2 2 io
0 3
1 -1
S2 1 ux
1 1
S3 1 ip
0 -5
S7 1 rp
0 0.1
b
0 0 4
0 0 4
0 0 4
0 0 9
x4
0 1
1 1
2 1
3 2
r
2 1
2 2
1 7
C0
n0
C1
n0
C2
n0
O0 0
n0
O1 1
n0
k3
2
5
6
J0 3
0 1
1 1
3 1
J1 3
1 1
2 1
3 1
J2 2
0 1
1 2
G0 4
0 1
1 2
2 3
3 1
G1 2
0 1
2 -1

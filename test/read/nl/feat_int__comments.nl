g3 0 1 0	# problem feat_int__comments
 9 3 1 0 0	# vars, constraints, objectives, ranges, eqns
 2 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 4 6 2	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 1 1 1 1 1	# discrete variables: binary, integer, nonlinear (b,c,o)
 13 7	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 0 0 0 0 0	# common exprs: b,c,o,c1,o1
b	#9 bounds (on variables)
0 0.5 2.5
0 0 5
0 0.5 2.5
0 0 5
0 0.5 2.5
0 0 5
0 0 4
0 0 1
0 0 9
x9	# initial guess
0 1.3
1 2
2 0.7
3 3
4 1.9
5 1
6 0.5
7 1
8 4
r	#3 ranges (rhs's)
1 100
2 -100
1 50
C0	#c1
o0	# + 
o2	#*
v0	#xb
o5	#^
v3	#ic
n2
o2	#*
o41	#sin
v2	#xc
v1	#ib
C1	#c2
o0	# + 
o5	#^
v2	#xc
n2
o2	#*
v3	#ic
v2	#xc
C2	#c3
n0
O0 0	#o
o54	#sumlist
3
o2	#*
o5	#^
v0	#xb
n2
v1	#ib
o2	#*
o44	#exp
v4	#xo
o5	#^
v5	#io
n2
o5	#^
v1	#ib
n3
k8	#intermediate Jacobian column lengths
2
3
5
7
7
7
9
11
J0 5
0 0
1 0
2 0
3 0
6 1
J1 4
2 0
3 0
7 1
8 1
J2 4
0 1
6 1
7 1
8 1
G0 7
0 0
1 0
4 0
5 0
6 1
7 2
8 3

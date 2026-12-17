g3 0 1 0	# problem feat_rows__comments
 6 10 1 2 2	# vars, constraints, objectives, ranges, eqns
 5 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 5 5 5	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 27 6	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 0 0 0 0 0	# common exprs: b,c,o,c1,o1
b	#6 bounds (on variables)
0 0.5 2.5
2 0.5
1 2.5
3
4 1.1
2 0
x6	# initial guess
0 1.3
1 0.7
2 1.9
3 0.3
4 1.1
5 2
r	#10 ranges (rhs's)
0 1 10
4 1.92
1 5
2 -5
3
0 -3 8
4 6.1
1 9
2 -1
3
C0	#n_range
o2	#*
v0	#x
v2	#z
C1	#n_eq
o0	# + 
o5	#^
v1	#y
n2
o2	#*
v4	#w
v0	#x
C2	#n_le
o2	#*
o41	#sin
v3	#u
v0	#x
C3	#n_ge
o5	#^
v2	#z
n3
C4	#n_free
o2	#*
o2	#*
v0	#x
v3	#u
v2	#z
C5	#l_range
n0
C6	#l_eq
n0
C7	#l_le
n0
C8	#l_ge
n0
C9	#l_free
n0
O0 0	#o
o54	#sumlist
3
o2	#*
v0	#x
v1	#y
o44	#exp
o1	# - 
v2	#z
v3	#u
o5	#^
v4	#w
n2
k5	#intermediate Jacobian column lengths
7
11
16
20
22
J0 3
0 0
2 0
3 1
J1 3
0 0
1 0
4 0
J2 2
0 0
3 0
J3 2
1 -1
2 0
J4 3
0 0
2 0
3 0
J5 3
0 1
1 1
5 -1
J6 3
2 2
3 1
5 1
J7 3
0 1
2 -1
5 1
J8 3
1 1
4 1
5 1
J9 2
0 1
5 1
G0 6
0 0
1 0
2 0
3 0
4 0
5 1

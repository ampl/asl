g3 0 1 0	# problem dvif
 3 1 1 0 0	# vars, constraints, objectives, ranges, eqns
 1 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 3 3	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 1 0 0 0 1	# common exprs: b,c,o,c1,o1
b	#3 bounds (on variables)
0 0.5 2.5
0 0.5 2.5
0 0.5 2.5
x3	# initial guess
0 1.31
1 0.7
2 1.9
r	#1 ranges (rhs's)
1 100
V3 1 0	#d
0 2
o35	# if 
o22	# < 
v0	#x
v1	#y
n1
n2
C0	#c
o0	# + 
o2	#*
v3	#d
v1	#y
o2	#*
v0	#x
v2	#z
V4 1 2	#e
2 3
o35	# if 
o22	# < 
v0	#x
v1	#y
n1
n2
O0 0	#o
o0	# + 
o2	#*
v4	#e
o5	#^
v1	#y
n2
o5	#^
v3	#d
n2
k2	#intermediate Jacobian column lengths
1
2
J0 3
0 0
1 0
2 0
G0 3
0 0
1 0
2 0

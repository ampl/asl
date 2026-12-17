g3 0 1 0	# problem drv_err_wd1o
 2 1 2 0 0	# vars, constraints, objectives, ranges, eqns
 1 2	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 2 2 2	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 2 4	# nonzeros in Jacobian, gradients
 2 1	# max name lengths: constraints, variables
 0 0 0 0 1	# common exprs: b,c,o,c1,o1
b	#2 bounds (on variables)
0 0 4
0 0 4
x2	# initial guess
0 1
1 0
r	#1 ranges (rhs's)
1 3
C0	#c0
o2	#*
v0	#x
v1	#y
O0 0	#o0
o0	# + 
o5	#^
v0	#x
n2
o5	#^
v1	#y
n2
V2 0 3	#d
o39	#sqrt
v1	#y
O1 0	#o1
o0	# + 
o2	#*
v2	#d
v0	#x
o5	#^
v0	#x
n2
k1	#intermediate Jacobian column lengths
1
J0 2
0 0
1 0
G0 2
0 0
1 0
G1 2
0 0
1 0

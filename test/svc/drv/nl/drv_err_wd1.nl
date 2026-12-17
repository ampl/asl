g3 0 1 0	# problem drv_err_wd1
 2 2 1 0 0	# vars, constraints, objectives, ranges, eqns
 2 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 2 2 2	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 4 2	# nonzeros in Jacobian, gradients
 2 1	# max name lengths: constraints, variables
 1 0 0 1 0	# common exprs: b,c,o,c1,o1
b	#2 bounds (on variables)
0 0 4
0 0 4
x2	# initial guess
0 1
1 0
r	#2 ranges (rhs's)
1 3
1 5
V2 0 0	#t
o0	# + 
o5	#^
v0	#x
n2
o2	#*
v0	#x
v1	#y
V3 0 1	#d
o39	#sqrt
v1	#y
C0	#c0
o0	# + 
v2	#t
o2	#*
v3	#d
v0	#x
C1	#c1
o0	# + 
v2	#t
o2	#*
v0	#x
v1	#y
O0 0	#o
o0	# + 
v2	#t
o5	#^
v0	#x
n2
k1	#intermediate Jacobian column lengths
2
J0 2
0 0
1 0
J1 2
0 0
1 0
G0 2
0 0
1 0

g3 0 1 0	# problem op_pow__comments
 3 2 1 0 0	# vars, constraints, objectives, ranges, eqns
 2 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 6 3	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 1 0 0 0 0	# common exprs: b,c,o,c1,o1
b	#3 bounds (on variables)
0 0.5 2.5
0 0.5 2.5
0 0.5 2.5
x3	# initial guess
0 1.3
1 0.7
2 1.9
r	#2 ranges (rhs's)
1 100
2 -100
V3 0 0	#d
o5	#^
o0	# + 
v0	#x
v1	#y
v2	#z
C0	#c1
o0	# + 
o2	#*
o5	#^
v2	#z
v0	#x
v1	#y
o2	#*
v3	#d
v0	#x
C1	#c2
o1	# - 
o5	#^
o2	#*
v0	#x
v2	#z
v1	#y
o5	#^
v2	#z
n2
O0 0	#o
o54	#sumlist
5
v3	#d
o5	#^
v0	#x
v1	#y
o2	#*
v2	#z
o5	#^
v1	#y
v2	#z
o5	#^
v0	#x
n0.6400000000000001
o5	#^
n0.8
v1	#y
k2	#intermediate Jacobian column lengths
2
4
J0 3
0 0
1 0
2 0
J1 3
0 0
1 0
2 0
G0 3
0 0
1 0
2 0

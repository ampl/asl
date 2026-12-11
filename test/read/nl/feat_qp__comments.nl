g3 0 1 0	# problem feat_qp__comments
 3 5 4 0 0	# vars, constraints, objectives, ranges, eqns
 4 4	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 3 3 3	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 14 11	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 1 0 0 0 1	# common exprs: b,c,o,c1,o1
b	#3 bounds (on variables)
0 0.5 2.5
0 0.5 2.5
0 0.5 2.5
x3	# initial guess
0 1.3
1 0.7
2 1.9
r	#5 ranges (rhs's)
1 100
2 -100
1 100
1 100
2 1
V3 0 0	#nl(d)
o2	#*
v0	#x
v1	#y
C0	#qc1
o54	#sumlist
3
o5	#^
v0	#x
n2
o5	#^
v1	#y
n2
o5	#^
v2	#z
n2
C1	#qc2
o1	# - 
o2	#*
v0	#x
v2	#z
o2	#*
v1	#y
o0	# + 
v0	#x
n1
C2	#qdv
o0	# + 
v3	#nl(d)
o5	#^
v0	#x
n2
C3	#nqc
o44	#exp
v0	#x
C4	#lc
n0
O0 0	#q
o54	#sumlist
5
o2	#*
n2
o5	#^
v0	#x
n2
o2	#*
o2	#*
n3
v0	#x
v1	#y
o16	#-
o5	#^
v1	#y
n2
o2	#*
o0	# + 
v0	#x
v2	#z
o0	# + 
v1	#y
o2	#*
n-2
v2	#z
n1.5
V4 1 7	#d
2 1
v3	#nl(d)
O1 0	#qd
o5	#^
v4	#d
n2
O2 0	#lin
n3
O3 0	#nq
o2	#*
o2	#*
v0	#x
v1	#y
v2	#z
k2	#intermediate Jacobian column lengths
5
10
J0 3
0 0
1 0
2 0
J1 3
0 0
1 2
2 0
J2 3
0 0
1 0
2 1
J3 2
0 0
1 1
J4 3
0 1
1 1
2 1
G0 3
0 4
1 0
2 -1
G1 3
0 1
1 0
2 0
G2 2
0 1
1 -2
G3 3
0 0
1 0
2 0

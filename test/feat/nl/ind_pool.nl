g3 0 1 0	# problem ind_pool
 8 7 1 0 3	# vars, constraints, objectives, ranges, eqns
 6 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 7 8 6	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 26 7	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 3 1 0 0 2	# common exprs: b,c,o,c1,o1
b
0 0.1 300
0 0.1 300
0 0.1 200
0 0.1 200
0 0.1 200
0 0.1 200
0 1 3
0 0.1 300
x8
0 50
1 50
2 40
3 40
4 30
5 30
6 2
7 50
r
4 0.5
4 0
1 0
1 0
1 100
1 200
4 0
V8 2 0
0 1
1 1
n0.5
V9 2 0
2 1
4 1
n0
V10 2 0
3 1
5 1
n0
V11 2 0
2 1
3 1
n0
C0
o1
v8
v11
C1
o2
v6
v11
C2
o0
o2
n-2.5
v9
o2
v6
v2
C3
o0
o2
n-1.5
v10
o2
v6
v3
C4
o2
v9
o0
o2
n0.001
v8
n1
C5
o2
v10
o0
o2
n0.001
v8
n1
C6
n0
V12 3 8
0 6
1 16
7 10
o2
n0.5
v8
V13 0 8
o0
o2
n15
v10
o2
n9
v9
O0 1
o54
3
v13
o16
v12
o2
n-0.001
o5
v8
n2
k7
4
8
12
16
19
22
25
J0 4
0 0
1 0
2 0
3 0
J1 5
0 -3
1 -1
2 0
3 0
6 0
J2 3
2 0
4 2
6 0
J3 3
3 0
5 2
6 0
J4 4
0 0
1 0
2 0
4 0
J5 4
0 0
1 0
3 0
5 0
J6 3
4 1
5 1
7 -1
G0 7
0 0
1 0
2 0
3 0
4 0
5 0
7 0

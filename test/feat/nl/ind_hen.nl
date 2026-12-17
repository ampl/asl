g3 0 1 0	# problem ind_hen
 7 5 1 0 3	# vars, constraints, objectives, ranges, eqns
 1 1	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 6 6 6	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 18 7	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 8 0 0 0 1	# common exprs: b,c,o,c1,o1
b
0 320 380
0 300 340
0 290 310
0 300 350
0 10 200
0 10 200
0 0 100
x7
0 350
1 330
2 300
3 325
4 80
5 60
6 20
r
1 50
4 800
4 0
4 -1305
2 5
V7 1 0
3 -1
n400
V8 2 0
0 1
2 -1
n0
V9 2 0
0 1
2 -1
n5
V10 1 0
1 1
n-290
V11 0 0
o5
o3
o2
o2
v7
v8
o0
v7
v8
n2
n0.3333333333333333
V12 0 0
o5
o3
o2
o2
v9
v10
o0
v9
v10
n2
n0.3333333333333333
V13 0 0
o3
v4
o2
n0.8
v11
V14 0 0
o3
v5
o2
n0.6
v12
C0
o0
v14
v13
C1
n0
C2
n0
C3
n0
C4
n0
V15 0 6
o11
4
v10
v9
v8
v7
O0 0
o54
3
o2
n1000
o5
v13
n0.6
o2
n1000
o5
v14
n0.6
o2
n5
o5
o12
2
n0
o1
n15
v15
n2
k6
3
5
8
11
14
17
J0 6
0 0
1 0
2 0
3 0
4 0
5 0
J1 2
0 2
4 1
J2 3
0 -2
1 2
5 1
J3 5
2 -1.5
3 -3
4 1
5 1
6 1
J4 2
2 -1
3 1
G0 7
0 0
1 0
2 0
3 0
4 0
5 0
6 80

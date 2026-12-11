g9 0 1 0 2 20190616 0 4 1 4	# problem svc_sos
 15 9 1 0 3	# vars, constraints, objectives, ranges, eqns
 0 0	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 0 0 0	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 3 1 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 26 11	# nonzeros in Jacobian, gradients
 17 18	# max name lengths: constraints, variables
 0 0 0 0 0	# common exprs: b,c,o,c1,o1
S0 7 sosno
0 1
1 1
2 1
3 -2
4 -2
5 -2
6 -2
S0 7 ref
0 1
1 2
2 3
3 10
4 20
5 30
6 40
S0 2 priority
1 9
14 4
S0 7 sos
7 17
8 17
11 18
9 17
12 18
10 17
13 18
S1 5 sos
4 19
5 18
6 18
7 18
8 18
S4 4 sosref
7 -1
8 0
9 1
10 2.5
b
0 0 1
0 0 1
0 0 1
0 0 1
0 0 1
0 0 1
0 0 1
0 0 2
2 0
2 0
0 0 2
0 0 1
0 0 1
0 0 1
0 0 5
r
2 0.5
4 1
2 1
4 1
4 1
1 0
1 0
1 0
1 0
C0
n0
C1
n0
C2
n0
C3
n0
C4
n0
C5
n0
C6
n0
C7
n0
C8
n0
O0 0
n0
k14
1
2
3
4
5
6
7
9
11
14
16
19
22
25
J0 3
0 1
1 1
2 1
J1 4
3 1
4 1
5 1
6 1
J2 4
7 -1
9 1
10 1
14 1
J3 2
8 1
9 1
J4 3
11 1
12 1
13 1
J5 2
7 1
11 -3
J6 3
8 1
11 -1
12 -1
J7 3
9 1
12 -1
13 -1
J8 2
10 1
13 -3
G0 11
0 1
1 2
2 3
3 -1
4 -1
5 -1
6 -1
7 1
9 2
10 -1
14 1

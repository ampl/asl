g3 0 1 0	# problem ind_kinet
 20 16 3 0 8	# vars, constraints, objectives, ranges, eqns
 16 3	# nonlinear constraints, objectives
 0 0	# network constraints: nonlinear, linear
 16 18 16	# nonlinear vars in constraints, objectives, both
 0 0 0 1	# linear network variables; functions; arith, flags
 0 0 0 0 0	# discrete variables: binary, integer, nonlinear (b,c,o)
 58 27	# nonzeros in Jacobian, gradients
 0 0	# max name lengths: constraints, variables
 4 8 0 4 0	# common exprs: b,c,o,c1,o1
b
0 300 420
0 300 420
0 300 420
0 300 420
0 0.01 2
0 0.01 2
0 0.01 2
0 0.01 2
0 0.5 5
0 0.5 5
0 0.5 5
0 0.5 5
0 -50 50
0 -50 50
0 -50 50
0 -50 50
0 0 2
0 0 2
0 0 2
0 0 2
x20
0 360
1 360
2 360
3 360
4 0.5
5 0.5
6 0.5
7 0.5
8 2
9 2
10 2
11 2
12 1
13 1
14 1
15 1
16 0.35
17 0.4
18 0.45
19 0.5
r
4 -1.5
4 0
4 0
4 0
4 0
4 0
4 0
4 0
1 30
1 30
1 30
1 30
1 80
1 80
1 80
1 80
V20 0 0
o2
o2
n2e+07
o44
o16
o3
n50000
o2
n8.314
v0
o5
v4
n1.5
V21 0 0
o2
o2
n3e+07
o44
o16
o3
n52000
o2
n8.314
v1
o5
v5
n1.5
V22 0 0
o2
o2
n4e+07
o44
o16
o3
n54000
o2
n8.314
v2
o5
v6
n1.5
V23 0 0
o2
o2
n5e+07
o44
o16
o3
n56000
o2
n8.314
v3
o5
v7
n1.5
V24 0 0
o35
o28
v0
n370
o0
o2
n0.01
o1
v0
n370
n2
o12
2
n1
o0
n2
o2
n-0.02
o1
n370
v0
V25 0 0
o35
o28
v1
n370
o0
o2
n0.01
o1
v1
n370
n2
o12
2
n1
o0
n2
o2
n-0.02
o1
n370
v1
V26 0 0
o35
o28
v2
n370
o0
o2
n0.01
o1
v2
n370
n2
o12
2
n1
o0
n2
o2
n-0.02
o1
n370
v2
V27 0 0
o35
o28
v3
n370
o0
o2
n0.01
o1
v3
n370
n2
o12
2
n1
o0
n2
o2
n-0.02
o1
n370
v3
V28 0 0
o2
v24
o1
v0
n340
V29 0 0
o2
v25
o1
v1
n340
V30 0 0
o2
v26
o1
v2
n340
V31 0 0
o2
v27
o1
v3
n340
C0
o16
o2
v8
v20
C1
o16
o2
v9
v21
C2
o16
o2
v10
v22
C3
o16
o2
v11
v23
C4
o2
v8
v20
C5
o2
v9
v21
C6
o2
v10
v22
C7
o2
v11
v23
C8
o1
o2
o2
n50
v8
v20
v28
C9
o1
o2
o2
n50
v9
v21
v29
C10
o1
o2
o2
n50
v10
v22
v30
C11
o1
o2
o2
n50
v11
v23
v31
V32 1 13
12 1
v28
C12
o15
v32
V33 1 14
13 1
v29
C13
o15
v33
V34 1 15
14 1
v30
C14
o15
v34
V35 1 16
15 1
v31
C15
o15
v35
O0 0
o54
4
o2
n0.01
o5
v12
n2
o2
n0.01
o5
v13
n2
o2
n0.01
o5
v14
n2
o2
n0.01
o5
v15
n2
O1 1
o54
4
o2
n-0.01
o2
v20
v8
o2
n-0.01
o2
v21
v9
o2
n-0.01
o2
v22
v10
o2
n-0.01
o2
v23
v11
O2 0
o54
4
o2
n0.01
o5
o1
v1
v0
n2
o2
n0.01
o5
o1
v2
v1
n2
o2
n0.01
o5
o1
v3
v2
n2
o11
2
v17
v16
k19
4
8
12
16
20
24
28
31
34
37
40
43
45
47
49
51
53
55
57
J0 3
0 0
4 -1
8 0
J1 4
1 0
4 1
5 -1
9 0
J2 4
2 0
5 1
6 -1
10 0
J3 4
3 0
6 1
7 -1
11 0
J4 4
0 0
4 0
8 0
16 -1
J5 5
1 0
5 0
9 0
16 1
17 -1
J6 5
2 0
6 0
10 0
17 1
18 -1
J7 5
3 0
7 0
11 0
18 1
19 -1
J8 4
0 0
4 0
8 0
12 -1
J9 4
1 0
5 0
9 0
13 -1
J10 4
2 0
6 0
10 0
14 -1
J11 4
3 0
7 0
11 0
15 -1
J12 2
0 0
12 0
J13 2
1 0
13 0
J14 2
2 0
14 0
J15 2
3 0
15 0
G0 8
8 1
9 1
10 1
11 1
12 0
13 0
14 0
15 0
G1 13
0 0
1 0
2 0
3 0
4 0
5 0
6 0
7 0
8 0
9 0
10 0
11 0
19 1
G2 6
0 0
1 0
2 0
3 0
16 0
17 0

# AC optimal power flow on 4 buses (power systems): flows as defined
# variables with sin and cos of angle differences and products of
# voltages, shared by the balances, the line limits and the cost.
# Range rows, a fixed reference angle, a quadratic cost.

set N := 1..4;
set Lines within {N, N} := {(1,2), (1,3), (2,3), (2,4), (3,4)};
param g {Lines};
param b {Lines};
param Pd {N};
param Qd {N};

var V {N} >= 0.9, <= 1.1, := 1.0;
var th {i in N} >= if i = 1 then 0 else -0.5,
    <= if i = 1 then 0 else 0.5, := if i = 1 then 0 else -0.05*i;
var Pg {N} >= 0, <= 3, := 0.8;
var Qg {N} >= -1, <= 1, := 0.2;

var p {(i,j) in Lines} = V[i]^2*g[i,j] - V[i]*V[j]
    *(g[i,j]*cos(th[i] - th[j]) + b[i,j]*sin(th[i] - th[j]));
var q {(i,j) in Lines} = -V[i]^2*b[i,j] - V[i]*V[j]
    *(g[i,j]*sin(th[i] - th[j]) - b[i,j]*cos(th[i] - th[j]));
var pr {(i,j) in Lines} = V[j]^2*g[i,j] - V[i]*V[j]
    *(g[i,j]*cos(th[j] - th[i]) + b[i,j]*sin(th[j] - th[i]));

minimize gen: sum {i in N} (0.1*Pg[i]^2 + 2*Pg[i] + 0.01*Qg[i]^2);

s.t. pbal {i in N}: Pg[i] - Pd[i] = sum {(i,j) in Lines} p[i,j]
    + sum {(j,i) in Lines} pr[j,i];
s.t. qbal {i in N}: -2 <= Qg[i] - Qd[i] - sum {(i,j) in Lines} q[i,j] <= 2;
s.t. smax {(i,j) in Lines}: p[i,j]^2 + q[i,j]^2 <= 4;

data;

param g := 1 2 4  1 3 3  2 3 5  2 4 2.5  3 4 4.5;
param b := 1 2 -12  1 3 -9  2 3 -15  2 4 -8  3 4 -13;
param Pd := 1 0  2 0.8  3 1.1  4 0.9;
param Qd := 1 0  2 0.3  3 0.4  4 0.35;

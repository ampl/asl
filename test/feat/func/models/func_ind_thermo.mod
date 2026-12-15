# Property calls of an equation-of-state library in a three-stage
# separation (IDAES-style flowsheets): component enthalpies from an
# imported function of reduced quantities, indexed by stage and
# component, mixed into stage enthalpies that the energy balances of
# two neighbouring stages and the objective share.  A fixed variable
# and constants among the arguments; a call with a string argument.

function xexpy;
function quad3;
function sel;

set St := 1..3;
set C := 1..2;
param cp {C};
param tc {C};

var T {St} >= 320, <= 380, := 350;
var P >= 1, <= 1, := 1;
var x {St, C} >= 0.1, <= 0.9, := 0.5;
var V {St} >= 1, <= 5, := 2.5;

var hc {s in St, i in C} = cp[i]*T[s]
    + xexpy(T[s]/tc[i], -tc[i]/T[s] + 0.1*P);
var h {s in St} = sum {i in C} x[s,i]*hc[s,i];
var phi {s in St} = quad3(x[s,1], T[s]/300, P) + sel('sq', V[s]/2);

minimize duty: sum {s in St} V[s]*h[s]/100 + sum {s in St} phi[s];

s.t. ebal {s in St: s > 1}: V[s]*h[s] - V[s-1]*h[s-1] <= 200;
s.t. frac {s in St}: x[s,1] + x[s,2] = 1;
s.t. phase {s in St}: phi[s]*x[s,1] - hc[s,2]/1000 >= -50;
s.t. top: h[3] - h[1] + sel('cube', T[1]/350) <= 300;

data;

param cp := 1 1.2  2 0.9;
param tc := 1 400  2 450;

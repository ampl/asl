# Reactor network with Arrhenius kinetics (CSTRs in series): rates
# exp(-E/(R T)) as defined variables shared by the mass and energy
# balances, a piecewise heat-transfer law written with if-then-else
# and max/min, and three objectives (cost, yield, a smoothness term)
# that share the defined variables, as a multi-objective study has.

set R := 1..4;
param E {R};
param k0 {R};

var T {R} >= 300, <= 420, := 360;
var ca {R} >= 0.01, <= 2, := 0.5;
var cb {r in R} >= 0, <= 2, := 0.3 + 0.05*r;
var tau {R} >= 0.5, <= 5, := 2;
var Q {R} >= -50, <= 50, := 1;

var rate {r in R} = k0[r]*exp(-E[r]/(8.314*T[r]))*ca[r]^1.5;
var ua {r in R} = if T[r] >= 370 then 2 + 0.01*(T[r] - 370)
    else max(1, 2 - 0.02*(370 - T[r]));
var heat {r in R} = ua[r]*(T[r] - 340) + Q[r];

minimize cost: sum {r in R} (tau[r] + 0.01*Q[r]^2);
maximize yield: cb[4] - 0.1*sum {r in R} rate[r]*tau[r]/10;
minimize smooth: sum {r in R: r > 1} (T[r] - T[r-1])^2/100
    + min(cb[1], cb[2]);

s.t. mba {r in R}: (if r = 1 then 1.5 else ca[r-1]) - ca[r]
    - tau[r]*rate[r] = 0;
s.t. mbb {r in R}: (if r = 1 then 0 else cb[r-1]) - cb[r]
    + tau[r]*rate[r] = 0;
s.t. ebal {r in R}: 50*tau[r]*rate[r] - heat[r] <= 30;
s.t. hmax {r in R}: abs(heat[r]) <= 80;

data;

param E := 1 50000  2 52000  3 54000  4 56000;
param k0 := 1 2e7  2 3e7  3 4e7  4 5e7;

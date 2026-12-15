# Isothermal flash of three components (process flowsheets): Antoine
# vapor pressures as defined variables shared by the Rachford-Rice
# equation, the phase balances and the objective; K values are defined
# variables of defined variables.  Fixed feed (lower = upper bound).

set C := 1..3;
param A {C};
param B {C};
param Cc {C};
param z {C};

var T >= 330, <= 420, := 370;
var P >= 0.8, <= 3, := 1.6;
var beta >= 0.1, <= 0.9, := 0.45;
var F >= 10, <= 10, := 10;
var x {C} >= 0.01, <= 0.99, := 0.33;
var y {C} >= 0.01, <= 0.99, := 0.33;

var psat {i in C} = exp(A[i] - B[i]/(T + Cc[i]));
var K {i in C} = psat[i]/P;
var L = F*(1 - beta);

minimize cost: 0.02*T + 3/P + sum {i in C} (y[i] - K[i]*x[i])^2
    + 0.1*L*beta;

s.t. rr: sum {i in C} z[i]*(K[i] - 1)/(1 + beta*(K[i] - 1)) = 0;
s.t. liq {i in C}: x[i]*(1 + beta*(K[i] - 1)) = z[i];
s.t. vap {i in C}: y[i] - K[i]*x[i] = 0;
s.t. sumxy: sum {i in C} (y[i] - x[i]) = 0;
s.t. duty: 0 <= L*sum {i in C} x[i]*psat[i] <= 500;

data;

param A := 1 9.2  2 9.6  3 10.1;
param B := 1 2700  2 3000  3 3400;
param Cc := 1 -50  2 -55  3 -60;
param z := 1 0.3  2 0.45  3 0.25;

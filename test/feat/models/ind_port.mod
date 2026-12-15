# Portfolio with transaction costs (finance): variance as a double sum,
# an entropy term x*log(x), a 3/2 power of the trades, a utility with
# log, two objectives, and a variable used only linearly.

set A := 1..5;
param mu {A};
param x0 {A};
param S {i in A, j in A} := if i = j then 0.04 + 0.01*i
    else 0.005*(1 + (i + j) mod 3);

var x {A} >= 0.01, <= 0.6, := 0.2;
var tr {A} >= 0.001, <= 0.5, := 0.05;
var cash >= 0, <= 0.3, := 0.05;

var ret = sum {i in A} mu[i]*x[i] + 0.02*cash;
var risk = sum {i in A, j in A} S[i,j]*x[i]*x[j];
var tcost = sum {i in A} 0.01*tr[i]^1.5;

maximize util: log(1 + ret - tcost) - 2*risk
    - 0.01*sum {i in A} x[i]*log(x[i]);
minimize var_only: risk + tcost;

s.t. budget: sum {i in A} x[i] + cash + sum {i in A} 0.005*tr[i] = 1;
s.t. trade {i in A}: tr[i]^2 >= (x[i] - x0[i])^2;
s.t. rmax: sqrt(risk) <= 0.3;

data;

param mu := 1 0.08  2 0.11  3 0.06  4 0.13  5 0.09;
param x0 := 1 0.2  2 0.2  3 0.2  4 0.2  5 0.2;

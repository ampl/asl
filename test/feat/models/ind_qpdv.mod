# Quadratic tracking with defined positions: a portfolio's active
# weights are defined variables (holdings minus benchmark), and the
# tracking error, the turnover penalty and the risk limits are squared
# sums of them.  A hedge leg written as the same flow (net = buy - sell,
# and a residual net - buy + sell that is identically zero) gives
# squared sums whose quadratic terms cancel (in "flat", the only
# squared sum), and a defined variable that is identically zero.  QP
# drivers must see the same Q as the Hessian.

set A := 1..3;

param bench {a in A} := 0.2 + 0.1*a;
param vol {a in A} := 0.1 + 0.05*a;

var w {A} >= 0, <= 1, := 0.3;
var buy >= 0, <= 1, := 0.4;
var sell >= 0, <= 1, := 0.1;

var act {a in A} = w[a] - bench[a];
var net = buy - sell;
var gap = net - buy + sell;

minimize track:
    sum {a in A} (vol[a]*act[a])^2
    + (act[1] - 2*act[2] + 0.5*act[3])^2
    + 0.1*(net - buy + sell)^2
    + (gap + 0.5*w[1])^2;

s.t. budget: sum {a in A} w[a] + net = 1;
s.t. risk: (act[2] - act[1])^2 + (2*act[3] + w[1])^2 <= 0.5;
s.t. hedge: (net - buy + sell + 0.1)^2 <= 1;
s.t. flat: (net - buy + sell)^2 + w[2] <= 1;

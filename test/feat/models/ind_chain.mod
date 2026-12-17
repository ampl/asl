# A long recurrence of defined variables (a discretized trajectory or
# a cascade of stages: each state a nonlinear function of the one
# before and of a control), read through to the objective and to path
# constraints on every fifth stage: deep chains of shared defined
# variables for the Hessian funnels and the derivative chains.

param N := 30;

var u {1..N} >= -1, <= 1, := 0.1;
var p >= 0.5, <= 2, := 1;

var s {k in 0..N} = if k = 0 then 0.5
    else s[k-1] + 0.05*(p*u[k] - s[k-1]^2 + sin(s[k-1]));

minimize o: (s[N] - 0.8)^2 + 0.01*sum {k in 1..N} u[k]^2 + p^2/100;

s.t. path {k in 5..N by 5}: s[k]*p <= 1.5;
s.t. smooth {k in 2..N}: (u[k] - u[k-1])^2 <= 0.5;

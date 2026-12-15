# Residuals of a balance that a defined variable already closes (a
# storage accumulation acc = fin - fout, and penalties or correction
# factors written on acc - fin + fout): the linear form inside the
# nonlinear functions is identically zero or a constant once the
# defined variable is substituted, and acc is used elsewhere too.

set T := 1..3;

var fin {T} >= 0.1, <= 3, := 1.2;
var fout {T} >= 0.1, <= 3, := 0.9;
var p {T} >= 0.5, <= 2, := 1;

var acc {t in T} = fin[t] - fout[t];

minimize cost: sum {t in T} (p[t]*fin[t]
    + 10*log(1 + (acc[t] - fin[t] + fout[t])^2)
    + fin[t]*exp(0.1*(acc[t] + fout[t] - fin[t] + 1)));

s.t. store {t in T}: acc[t]*p[t] <= 2;
s.t. ramp {t in T: t > 1}: (acc[t] - acc[t-1])^2 <= 1;

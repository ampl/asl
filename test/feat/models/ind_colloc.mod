# Optimal control of a batch reactor by collocation (dynamic
# optimization): states and controls at 7 points, right-hand sides as
# defined variables of defined variables (rates of the Arrhenius type),
# shared by neighbouring collocation equations and the path
# constraints; the objective integrates a cost by the trapezoid rule.
# No constant in the linear part of a defined variable that a row uses
# linearly: AMPL moves it to the row's bounds, but its .body, the
# oracle of the .exp file, keeps it.

param nt := 6;
param h := 1/nt;
set T := 0..nt;

var ca {T} >= 0.05, <= 1.2, := 0.8;
var cb {T} >= 0, <= 1, := 0.2;
var tk {T} >= 300, <= 380, := 340;
var u {T} >= 0, <= 1, := 0.5;

var k1 {t in T} = 4000*exp(-2500/tk[t]);
var k2 {t in T} = 600000*exp(-5000/tk[t]);
var r1 {t in T} = k1[t]*ca[t]^2;
var r2 {t in T} = k2[t]*cb[t];
var fa {t in T} = -r1[t];
var fb {t in T} = r1[t] - r2[t];
var ft {t in T} = 50*u[t] + 20*r1[t] - 10*r2[t] - 30*r1[t]*r2[t];

maximize yield: cb[nt] - 0.01*h*sum {t in T: t > 0}
    (u[t]^2 + u[t-1]^2)/2;

s.t. init_a: ca[0] = 1;
s.t. init_b: cb[0] = 0;
s.t. init_t: tk[0] = 330;
s.t. da {t in T: t > 0}: ca[t] = ca[t-1] + h*(fa[t] + fa[t-1])/2;
s.t. db {t in T: t > 0}: cb[t] = cb[t-1] + h*(fb[t] + fb[t-1])/2;
s.t. dt {t in T: t > 0}: tk[t] = tk[t-1] + h*(ft[t] + ft[t-1])/2;
s.t. tmax {t in T}: tk[t] + 0.1*r1[t] <= 375;

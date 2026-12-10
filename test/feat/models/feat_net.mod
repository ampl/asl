# Network nodes and arcs: linear arcs, an arc with a nonlinear cost, a
# nonlinear node constraint, next to ordinary variables and constraints.

set N := 1..3;
set A within N cross N := {(1,2), (1,3), (2,3)};

var q >= 0.5, <= 2.5, := 1.3;

minimize cost;

node bal {i in N}: net_out = if i = 1 then 4 else if i = 3 then -4 else 0;

arc flow {(i,j) in A} >= 0, <= 5, := 1.5,
    from bal[i], to bal[j], obj cost 1 + i + j;

arc loss >= 0, <= 5, := 0.5, from bal[1], to bal[3] 0.9, obj cost 2;

minimize ncost: sum {(i,j) in A} flow[i,j]^2 + q*loss^2 + exp(q);

s.t. cap: flow[1,2]^2 + flow[1,3]*q <= 100;

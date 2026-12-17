# A larger gas network (pipelines and compressors): 30 nodes on a ring
# with chords, 45 pipes with Weymouth equations, compressors on every
# fifth pipe with a fractional power of the pressure ratio, node
# pressures as defined variables shared by all pipes at the node.  The
# many distinct linear arguments and shared defined variables make the
# readers grow their tables.

param nn := 30;
set Nd := 1..nn;
param from {k in 1..45} := if k <= 30 then k else 2*(k - 30) - 1;
param to {k in 1..45} := if k <= 30 then (k mod nn) + 1
    else ((2*(k - 30) + 8) mod nn) + 1;
param W {k in 1..45} := 0.5 + 0.01*k;
param dem {i in Nd} := if i = 1 then -3 else 0.1 + 0.002*i;

var ps {Nd} >= 40, <= 70, := 55;
var f {1..45} >= 0.05, <= 4, := 0.5;
var r {k in 1..45: k mod 5 = 0} >= 1, <= 1.6, := 1.2;

var pin {k in 1..45} = if k mod 5 = 0 then r[k]*ps[from[k]]
    else ps[from[k]];
var dp {k in 1..45} = pin[k]^2 - ps[to[k]]^2;
var pow {k in 1..45: k mod 5 = 0} = f[k]*(r[k]^0.23 - 1)/0.23;

minimize cost: sum {k in 1..45: k mod 5 = 0} pow[k]
    + 0.001*sum {i in Nd} (ps[i] - 55)^2;

s.t. weym {k in 1..45}: f[k]^2 - W[k]*dp[k]/1000 <= 1;
s.t. bal {i in Nd}: sum {k in 1..45: to[k] = i} f[k]
    - sum {k in 1..45: from[k] = i} f[k] = dem[i];
s.t. hp {k in 1..45: k mod 5 = 0}: pin[k] <= 95;

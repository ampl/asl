# Gas transmission network (Weymouth equations): flow times |flow|
# against the difference of squared pressures, compressor power with a
# fractional power of the pressure ratio, and a defined variable for
# each pipe used by its equation and by the bound on the inlet.

set Nd := 1..4;
set Pp within {Nd, Nd} := {(1,2), (2,3), (2,4), (3,4)};
param W {Pp};
param dem {Nd};

var pr {Nd} >= 30, <= 70, := 50;
var f {Pp} >= 0.2, <= 4, := 1;
var s >= 0.5, <= 4, := 2.5;
var r >= 1.05, <= 1.8, := 1.3;

var dp2 {(i,j) in Pp} = (if i = 1 then (r*pr[i])^2 else pr[i]^2)
    - pr[j]^2;
var power = s*((r^0.23 - 1)/0.23);

minimize cost: 3*power + 0.01*sum {(i,j) in Pp} f[i,j]*abs(f[i,j])
    + sum {i in Nd} 0.001*(pr[i] - 50)^2;

s.t. weym {(i,j) in Pp}: f[i,j]*abs(f[i,j]) = W[i,j]*dp2[i,j]/100;
s.t. bal {k in Nd: k > 1}: sum {(i,k) in Pp} f[i,k]
    - sum {(k,j) in Pp} f[k,j] = dem[k];
s.t. sup: s = sum {(1,j) in Pp} f[1,j];
s.t. maxp: pr[1]*r + 0.01*dp2[1,2] <= 120;

data;

param W := 1 2 0.6  2 3 0.8  2 4 0.5  3 4 0.9;
param dem := 1 0  2 0.5  3 1.1  4 0.9;

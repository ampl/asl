# Water distribution network (Hazen-Williams head loss): flow times a
# fractional power of its absolute value, pumps with a quadratic head
# curve, and a tank level with a fixed variable; heads as defined
# variables shared by neighbouring pipes.

set Nd := 1..5;
set Pp within {Nd, Nd} := {(1,2), (2,3), (2,4), (3,5), (4,5)};
param R {(i,j) in Pp} := 0.002*(i + 2*j);
param dem {i in Nd} := if i = 1 then 0 else 0.1*i;

var q {Pp} >= 0.1, <= 3, := 0.6;
var hn {Nd} >= 50, <= 120, := 80;
var hp >= 0, <= 40, := 20;
var qp >= 0.2, <= 3, := 1.4;
var lev >= 60, <= 60, := 60;

var head {i in Nd} = if i = 1 then lev + hp else hn[i];
var loss {(i,j) in Pp} = R[i,j]*q[i,j]*abs(q[i,j])^0.852;

minimize energy: qp*hp/0.75 + 0.1*sum {(i,j) in Pp} loss[i,j]^2;

s.t. hw {(i,j) in Pp}: head[i] - head[j] = loss[i,j];
s.t. bal {k in Nd: k > 1}: sum {(i,k) in Pp} q[i,k]
    - sum {(k,j) in Pp} q[k,j] = dem[k];
s.t. src: qp = sum {(1,j) in Pp} q[1,j];
s.t. pump: hp <= 40 - 4*qp^2;
s.t. press {k in Nd: k > 1}: head[k] >= 55;

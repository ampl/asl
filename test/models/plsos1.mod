# Ranges and constraint groups next to a nonconvex piecewise-linear
# term, which AMPL turns into variables and constraints with SOS2 data
# (suffixes sos, sosno, ref).  suf_sos removes those again, so n_var
# and n_con are lower after it: Hessian-vector products with helper
# threads made before suf_sos must not keep the old sizes.

param N := 40;

var x {1..N} >= -2, <= 3, := 0.5;
var z >= -2, <= 3, := 0.3;

minimize o:
    sum {i in 1..N-1} x[i]*x[i+1] + <<0, 1; -1, 2, -1>> z;

s.t. c {i in 1..N-2}:
    (x[i] + x[i+1] + x[i+2])^2 + sin(x[i]*x[i+1]) <= 10;

s.t. link: z + x[1] >= -1;

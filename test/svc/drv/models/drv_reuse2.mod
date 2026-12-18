# The mirror of drv_reuse1 for the shared defined variables (drvseq
# mode "reuse"):
#   s (a product) is shared by all functions: reused;
#   q (log) is used only by the constraints: computed again;
#   p (sqrt) is used only by the objectives: computed again.
# Every function's own operations store their partials: none is
# evaluated again, though their derivatives need q or p.

var x >= 0.5, <= 2, := 1;
var y >= 0.5, <= 2, := 1.5;
var z >= 0.5, <= 2, := 0.8;

var s = x*y;
var q = log(x + 3);
var p = sqrt(z);

minimize o1: s + p*y;
minimize o2: s*z + p;

s.t. c1: s + q*z <= 10;
s.t. c2: q + y*z <= 10;

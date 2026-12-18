# Values with want_deriv = 0, then derivatives at the same point
# (drvseq mode "reuse", solvers2 fg_read): which evaluations the
# derivative routines repeat.  sin, cos and a constant-base power skip
# their partial derivatives with want_deriv = 0; sums, products, abs,
# squares, exp and tanh beyond 175 store them anyway.
#   s (sin) is shared by all functions: computed again;
#   q (products) is used only by the constraints: reused;
#   p (products, abs) is used only by the objectives: reused.

var x >= 0.5, <= 2, := 1;
var y >= 0.5, <= 2, := 1.5;
var z >= 0.5, <= 2, := 0.8;

var s = sin(x);
var q = x*y;
var p = y*z + abs(z - 1);

# o1: own operations reused, s computed again
minimize o1: s*z + p;
# o2: exp keeps its partial: reused
minimize o2: p^2 + exp(y);
# o3: sin of its own: evaluated again
minimize o3: sin(y) + p;

# c1: own operations reused, s computed again
s.t. c1: s + q*z <= 10;
# c2: square of a variable: reused
s.t. c2: q + x^2 <= 10;
# c3: a reused range under cos: evaluated again
s.t. c3: q*cos(z) <= 10;
# c4: constant base: evaluated again
s.t. c4: 2^z + x*y <= 20;
# c5: tanh saturated at 200*x >= 175: its partial 0 is stored, reused
s.t. c5: tanh(200*x) + y*z <= 5;

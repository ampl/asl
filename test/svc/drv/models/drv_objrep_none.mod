# No objective replacement applies: the variable of the objective
# appears in two constraints.  With the replacement flags the problem
# must be the one read without them.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var t := 3;

minimize o: 2*t;

s.t. epi: t >= x^2 + x*y - log(y);
s.t. cap: t + x*y <= 50;

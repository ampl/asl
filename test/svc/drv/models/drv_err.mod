# Evaluation errors at the start point: the gradient of the objective o
# (sqrt at 0) and the value of the constraint cval (log at 0).  The
# objective o2 and the other constraints are defined there.

var x >= 0, <= 4, := 0;
var y >= 0, <= 4, := 0;
var z >= 0.5, <= 4, := 1;

minimize o: sqrt(x) + z^2;
minimize o2: z^2 + x*y;

s.t. cok: x*z + z^2 <= 10;
s.t. cval: log(y) + z >= -5;
s.t. lin: x + y + z <= 20;

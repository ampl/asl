# An evaluation error in a defined variable that an objective and a
# constraint share (log at 0 at the start point).  The objective o2 and
# the constraint cok do not use it.

var x >= 0, <= 4, := 0.5;
var y >= 0, <= 4, := 0;
var z >= 0.5, <= 4, := 1;

var d = log(y) + z;

minimize o: d^2 + x;
minimize o2: z^2 + x*y;

s.t. cok: x*z + z^2 <= 10;
s.t. cdv: d*z + x >= -50;

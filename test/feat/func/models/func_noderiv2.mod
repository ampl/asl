# Imported functions (svc/funccheck.c) with an argument that is
# computed but has no derivative (floor of an expression), next to an
# argument that has one: in the objective, in 14 constraints, in quad3
# and in a defined variable that two constraints share.  solvers2
# pfgh_read reserved room for the derivative flags of such a call only
# when an argument was a number, and wrote the flags past the end of
# its buffer.  With this many calls the buffer is a block of its own
# (256 bytes or more), where AddressSanitizer sees the overflow.

function xexpy;
function quad3;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

var d = xexpy(floor(x + y*z), y*z) + sin(z);

minimize o: xexpy(floor(2*x*y), z) + x^2;

s.t. c{i in 1..14}: xexpy(floor(x*(y + i/10)), x*z)*y <= 100;
s.t. q: quad3(floor(x + y), x*y, z) <= 100;
s.t. e1: d*y <= 100;
s.t. e2: d^2 <= 100;

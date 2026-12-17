# A derivative-only evaluation error in a defined variable that one
# constraint uses (an NL "c1" variable): sqrt at 0 at the start point.
# Only that constraint reports the error; the other constraint and
# the objective do not, whatever the call order.  The shared variable
# t before it checks the number in the error message (definition 2).

var x >= 0, <= 4, := 1;
var y >= 0, <= 4, := 0;

var t = x^2 + x*y;
var d = sqrt(y);

minimize o: x^2 + t;

s.t. c0: d*x + t <= 3;
s.t. c1: x*y + t <= 5;

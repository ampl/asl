# Many variables that enter only linearly, next to two nonlinear ones:
# the nonlinear variables come first in the .nl file, the linear ones
# after them.  Evaluation routines that work at the reader's copy of the
# last point (Lastx) must not use values of the linear variables that
# were never stored there.

var x := 0.4;
var y := 1.2;
var z {i in 1..60} >= 0, := 0.1 + 0.01*i;

minimize o:
    3.7*sin(x)*y + sum {i in 1..60} z[i];

s.t. c:
    2.5*exp(x*y) + sum {i in 1..60} i*z[i] <= 1000;

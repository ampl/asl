# Negative variable base with a nonintegral constant exponent at x0.

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var x >= -2, <= -0.5, := -1.25;

minimize o: signpow(x, 2.5);

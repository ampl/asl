# Negative constant base in a partially separable group of a sum.

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var x >= 0.5, <= 2, := 1.25;
var y >= 0.5, <= 2, := 0.8;

minimize o: signpow(-2, x + y) + sin(x);

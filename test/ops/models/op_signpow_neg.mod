# signpow(negative, .): one context (neg).

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var x >= 0.5, <= 2.5, := 1.31;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

minimize o: signpow(y - z, 2.5) + z*signpow(y - x, 2)
    + signpow(x - z, y);

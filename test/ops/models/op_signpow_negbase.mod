# Negative constant base, alone in an objective.

# AMPL has no syntax for operator 80: signpow is declared as an
# imported function, and the generator replaces its calls by the operator
# in the files AMPL wrote.
function signpow;

var y >= 0.5, <= 2, := 1.25;

minimize o: signpow(-2, y);

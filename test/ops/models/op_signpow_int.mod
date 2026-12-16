# signpow with constant integer exponents: 4 and 2 at a negative base,
# where signpow(x, R) = sign(x)*|x|^R differs from x^R, and 1 at a
# zero base (z).

function signpow;

var x >= -2, <= 2, := -1;
var y >= -2, <= 2, := 0.5;
var z >= -1, <= 1, := 0;

minimize o: signpow(x, 4) + y*signpow(x, 4) + y^2 + y*signpow(z, 1);

s.t. c1: signpow(x, 4)*y <= 5;
s.t. c2: y*signpow(z, 1) + signpow(x, 2) + z^2 <= 5;

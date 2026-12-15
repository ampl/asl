# Piecewise-linear costs of flow sums (supply chains, energy tariffs):
# the argument of each piecewise-linear term is a linear defined
# variable, with a coefficient other than 1, with a constant, or a sum
# of coefficient 1; next to smooth terms in the same variables.  AMPL
# accepts only variables as arguments of <<...>>.

var x >= 0.2, <= 3, := 1.2;
var y >= 0.2, <= 3, := 0.7;
var z >= 0.2, <= 3, := 1.6;

var s1 = x + 2*y + 0.5;
var s2 = x + z;
var s3 = 2*x - y;
var s4 = 3*z + 0.25;
var s5 = x + y + z;

minimize o: <<1; -1, 2>> s1 + <<2.5; 0.5, 3>> s2 + x^2 + y*z;

s.t. c1: <<0; 1, 3>> s3 + y^2 <= 10;
s.t. c2: <<4; 1, 2>> s4 - x*y >= -10;
s.t. c3: x + <<1.5; 2, 0.5>> s5 <= 20;

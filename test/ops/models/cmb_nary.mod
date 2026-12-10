# Operators with several operands: min and max of five operands (a
# constant, variables, expressions, a defined variable), a long sum, if
# with nonlinear branches and nested if, the forms of ^ (variable and
# constant base and exponent, negative and fractional exponents), a
# defined variable as base and inside min and max.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;
var w >= 0.5, <= 2.5, := 1.1;

var d = sin(x*y) + z;

minimize o:
    max(x*y, z^2, sin(w), 1.2, d)
    + min(x, y*z, exp(w/3), 2.1, d^2)
    + x*y + y*z + z*w + w*x + sin(x) + cos(y) + log(z) + sqrt(w);

s.t. c1: (if x*y > z then exp(x/3)*y else log(z + 1)*w) <= 100;
s.t. c2: (if (x > y and z < 2) or w >= 1
          then (if y*z > 1 then y^z else z^y) else 0) >= -100;
s.t. c3: max(min(x, y), min(z, w), abs(x - y)*w) <= 100;
s.t. c4: (x*y)^(z/2) + 2^w + x^(-1.5) + (y + z)^3 + w^0.5 >= -100;
s.t. c5: d^w + max(d, x)*min(d, y) <= 100;

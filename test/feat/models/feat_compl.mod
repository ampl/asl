# Complementarity conditions of each form: a variable with one bound
# against an inequality, a variable with two bounds against an
# expression, an equation with a free variable, next to an ordinary
# constraint.

var x >= 0, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z := 1.9;
var u >= 0, := 0.4;

minimize o: (x - 1)^2 + y*z + u^2;

s.t. cc1: 0 <= x complements x*y + z - 1 >= 0;
s.t. cc2: 0.5 <= y <= 2.5 complements exp(y) - z*u;
s.t. cc3: z complements x + y*z = 2.5;
s.t. cc4: u >= 0 complements x + y + z + u >= 1;
s.t. plain: x^2 + y^2 <= 100;

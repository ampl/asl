# Shapes of large process and planning models: the objective is one
# defined variable (a total cost); nonlinear defined variables appear
# only in linear positions of rows (a sum of unit costs); a row is a
# defined variable alone; purely linear variables are declared between
# the nonlinear ones; two objectives share defined variables.

var a >= 0.5, <= 2, := 1.2;
var s1 >= 0, <= 5, := 1;
var b >= 0.5, <= 2, := 0.8;
var s2 >= 0, <= 5, := 2;
var c >= 0.5, <= 2, := 1.5;

var u1 = a^2*b + exp(0.3*c);
var u2 = b*c/(1 + a);
var u3 = log(1 + a*c) + s1;
var total = u1 + 2*u2 + 3*u3 + 0.5*s2;

minimize cost: total;
minimize emis: u1*u2 + s2;

s.t. budget: u1 + u2 + u3 + s1 + s2 <= 20;
s.t. cap: u2 >= 0.1;
s.t. link: u3 - s1 <= 2;
s.t. mix: a + b + c + s2 = 5;

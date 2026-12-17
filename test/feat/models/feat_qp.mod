# Quadratic objectives and constraints: squares, products, a product of
# linear expressions, a quadratic defined variable, linear terms and a
# constant; a linear and a nonquadratic function for contrast.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= 0.5, <= 2.5, := 1.9;

var d = x*y + z;

minimize q:   2*x^2 + 3*x*y - y^2 + (x + z)*(y - 2*z) + 4*x - z + 1.5;
minimize qd:  d^2 + x;
minimize lin: x - 2*y + 3;
minimize nq:  x*y*z;

s.t. qc1: x^2 + y^2 + z^2 <= 100;
s.t. qc2: x*z - y*(x + 1) + 2*y >= -100;
s.t. qdv: d + x^2 <= 100;
s.t. lc:  x + y + z >= 1;
s.t. nqc: exp(x) + y <= 100;

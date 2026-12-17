# abs, min, max, if and a piecewise-linear term inside defined variables
# of every class (used by objectives and constraints, by several
# constraints, by several objectives, by one constraint, by one
# objective), in products with other terms in the same variables, and a
# defined variable of such defined variables.  The start point is away
# from the kinks.

var x >= -2, <= 2, := 0.7;
var y >= -2, <= 2, := -0.4;
var z >= -2, <= 2, := 1.3;
var w >= -2, <= 2, := 0.25;

# objectives and constraints
var db = abs(x*y - z) + max(x, y*z, w^2);
# two constraints
var dc = (if x*z > y then sin(x)*z else x*y^2) + min(y, z - x);
# two objectives
var dO = max(x - y, z*w)*exp(w/2);
# one constraint
var dc1 = <<0, 1; -1, 0.5, 2>> x + abs(z)*w*y;
# one objective
var do1 = min(x^2, y^2 + 0.1, z)*y;
# defined variables of defined ones
var dch = max(db, dc)*abs(dc1) + (if db > dO then db*dO else dO^2);

minimize o: db*x + dO + do1 + z^2;
maximize o2: dO*y - db;

s.t. c1: db + x*w <= 100;
s.t. c2: dc*z + y >= -100;
s.t. c3: dc^2 <= 100;
s.t. c4: dc1*dc1 + dch >= -100;

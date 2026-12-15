# min/max and piecewise-linear terms in if conditions, which are read
# without derivatives: the readers must not leave their derivative
# fields unset (fgh_read and pfg_read used them as indices)
var x := 1.5; var y := 2.5;
minimize o: if max(x, y) >= 1 then x*y else y^2;

# a piecewise-linear term in a max in a condition
s.t. c1: (if max(<<1; -1, 1>> x, y) >= 1 then x*x else y) <= 10;

# a piecewise-linear term in a condition, and in an if branch in a condition
s.t. c2: (if (if <<0; -1, 2>> y >= 0 then <<1; -1, 1>> x else y) >= 1
	then x*x else y) <= 10;

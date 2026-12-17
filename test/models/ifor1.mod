# An if whose condition is an "or" (true here), alone in the objective
# next to a product: the sparse Hessian structure must hold the x*y entry
# of the then branch (the solvers2 sphes structure lacked it: sphes gave
# 0 there, hvcomp the right value).
var x >= 0.25, <= 0.6, := 0.4;
var y >= 0.65, <= 0.9, := 0.7;
var z >= 1.1, <= 1.6, := 1.3;

minimize o: (if x > 1 or y < 1 then x*y^2 else sin(x)) + z*y;

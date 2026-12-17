# A power with a constant base.  Its partial derivative is computed
# with the value when want_deriv is nonzero and set to 0 otherwise, so
# values with want_deriv = 0 after derivatives at the same point must
# not leave the gradient there 0.

var x >= -4, <= 4, := 1;

minimize o: 2^x;

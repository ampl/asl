# Variables of every nonlinear kind, declared out of the order that
# AMPL gives them in the file (nonlinear in both, in constraints only,
# in objectives only, linear): the readers map them by nlvb, nlvc and
# nlvo.  Defined variables that only an objective uses, and defined
# variables that only constraints use.

var lin1 >= 0, <= 4, := 1;
var oo1 >= 0.5, <= 2, := 1.4;
var cc1 >= 0.5, <= 2, := 0.9;
var bb1 >= 0.5, <= 2, := 1.1;
var lin2 >= 0, <= 4, := 2;
var oo2 >= 0.5, <= 2, := 0.7;
var cc2 >= 0.5, <= 2, := 1.6;
var bb2 >= 0.5, <= 2, := 1.3;

var dob = oo1*oo2 + bb1^2;
var dcon = exp(0.5*cc1) + cc2*bb2;

minimize o: dob + oo1^3 + 2*lin1 + bb2*oo2;

s.t. r1: dcon + lin2 <= 20;
s.t. r2: dcon*cc1 - bb1 >= -20;
s.t. r3: cc2^2 + lin1 + lin2 <= 10;
s.t. r4: bb1*bb2 + oo1 <= 10;

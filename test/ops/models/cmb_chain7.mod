# Compositions of the smooth unary functions: outer f_i, inner f_(i+7)
# of 16 (terms 16-19: inner f_(i+7+3)); the inner values u_i are
# single-use defined variables, mapped into the outer domain by
# u/(1 + u^2).  The terms are in objectives, constraints and defined
# variables of every class, and in a defined variable of defined ones.

var v{1..6} >= -1, <= 1;
let v[1] := 0.3; let v[2] := -0.2; let v[3] := 0.45;
let v[4] := 0.7; let v[5] := -0.55; let v[6] := 0.15;

# inner values
var u0 = asinh(0 + 0.54*(v[1]*v[3] + v[5])/4);
var u1 = tanh(0 + 0.54*(v[2]*v[4] + v[6])/4);
var u2 = sin(0 + 0.54*(v[3]*v[5] + v[1])/4);
var u3 = cos(0 + 0.54*(v[4]*v[6] + v[2])/4);
var u4 = exp(0 + 0.54*(v[5]*v[1] + v[3])/4);
var u5 = acosh(2.1 + 0.81*(v[6]*v[2] + v[4])/4);
var u6 = log10(2.1 + 0.81*(v[1]*v[3] + v[5])/4);
var u7 = log(2.1 + 0.81*(v[2]*v[4] + v[6])/4);
var u8 = sqrt(2.1 + 0.81*(v[3]*v[5] + v[1])/4);
var u9 = tan(0 + 0.54*(v[4]*v[6] + v[2])/4);
var u10 = sinh(0 + 0.54*(v[5]*v[1] + v[3])/4);
var u11 = cosh(0 + 0.54*(v[6]*v[2] + v[4])/4);
var u12 = atan(0 + 0.54*(v[1]*v[3] + v[5])/4);
var u13 = asin(0 + 0.54*(v[2]*v[4] + v[6])/4);
var u14 = acos(0 + 0.54*(v[3]*v[5] + v[1])/4);
var u15 = atanh(0 + 0.54*(v[4]*v[6] + v[2])/4);
var u16 = cos(0 + 0.54*(v[5]*v[1] + v[3])/4);
var u17 = exp(0 + 0.54*(v[6]*v[2] + v[4])/4);
var u18 = acosh(2.1 + 0.81*(v[1]*v[3] + v[5])/4);
var u19 = log10(2.1 + 0.81*(v[2]*v[4] + v[6])/4);

# objectives and constraints
var db = acos(0 + 0.54*(u5/(1 + u5^2)))
    + 0.5*atanh(0 + 0.54*(u6/(1 + u6^2)));
# two constraints
var dc = asinh(0 + 0.54*(u7/(1 + u7^2)))
    *tanh(0 + 0.54*(u8/(1 + u8^2)));
# two objectives
var dO = sin(0 + 0.54*(u9/(1 + u9^2)))
    + v[1]*cos(0 + 0.54*(u10/(1 + u10^2)));
# one constraint
var dc1 = exp(0 + 0.54*(u11/(1 + u11^2)))
    - acosh(2.1 + 0.81*(u12/(1 + u12^2)));
# one objective
var do1 = log10(2.1 + 0.81*(u13/(1 + u13^2)))
    /(2 + log(2.1 + 0.81*(u14/(1 + u14^2)))^2);
# defined variables of defined ones
var dch = exp(db/8) + dc1*v[2];

minimize o:
    tan(0 + 0.54*(u0/(1 + u0^2)))
    + sinh(0 + 0.54*(u1/(1 + u1^2)))
    + cosh(0 + 0.54*(u2/(1 + u2^2)))
    + atan(0 + 0.54*(u3/(1 + u3^2)))
      *asin(0 + 0.54*(u4/(1 + u4^2)))
    + db + dO;
maximize o2: dO*v[5] + do1 + db;

s.t. c1: sqrt(2.1 + 0.81*(u15/(1 + u15^2)))
    + db*v[3] <= 100;
s.t. c2: db^2
    + tan(0 + 0.54*(u16/(1 + u16^2))) >= -100;
s.t. c3: dc
    + sinh(0 + 0.54*(u17/(1 + u17^2))) <= 100;
s.t. c4: dc*v[4] >= -100;
s.t. c5: dch
    + cosh(0 + 0.54*(u18/(1 + u18^2))) <= 100;
s.t. c6: atan(0 + 0.54*(u19/(1 + u19^2)))
    + dch*v[6] >= -100;

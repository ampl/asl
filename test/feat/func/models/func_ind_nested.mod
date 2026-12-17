# Imported functions whose arguments are other defined variables, some
# of them linear with a constant term, and calls nested in calls
# (correlations of correlations in process models); a call used only
# by the objective and one used by every row.

option linelim 0;

function xexpy;
function quad3;

var x >= 0.5, <= 2, := 1.1;
var y >= 0.5, <= 2, := 0.8;
var z >= 0.2, <= 1, := 0.6;
var w >= 0.2, <= 1, := 0.4;

var lin = x + 2*y + 0.25;
var lin2 = 0.5*lin + z - 0.1;
var f1 = xexpy(lin2, -z*w);
var f2 = quad3(f1, y, xexpy(w, -x/4));
var f3 = xexpy(f2/10, 0.1*lin);

minimize o: f3 + f1^2 + quad3(x, z, 0.5);

s.t. c1: f1 + f2 <= 40;
s.t. c2: f2*z - lin >= -40;
s.t. c3: f3 + lin2*w <= 60;
s.t. c4: f1*f3 + y >= -60;

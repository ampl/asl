# Imported functions (svc/funccheck.c): a string argument, the other
# argument a variable.

function xexpy;
function quad3;
function sel;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

minimize o: sel('sq', x) + sel('cube', y) + z^2;

s.t. c: sel('cube', x)*z + y^2 + z^2 <= 100;

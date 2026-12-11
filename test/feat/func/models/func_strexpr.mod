# Imported functions (svc/funccheck.c): a string argument, the other
# argument an expression.

function xexpy;
function quad3;
function sel;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

minimize o: sel('sq', x*y) + z^2;

s.t. c: sel('cube', x + y)*z + z^2 <= 100;

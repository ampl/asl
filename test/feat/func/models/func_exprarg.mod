# Imported functions (svc/funccheck.c): arguments that are expressions.

function xexpy;
function quad3;
function sel;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;
var z >= -1, <= 1, := 0.4;

minimize o: xexpy(x, y/2) + z^2;

s.t. c: xexpy(x*y, z) + quad3(x + y, y*z, z^2) <= 100;

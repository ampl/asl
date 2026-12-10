# A function no library provides: the readers must refuse the file, or
# with ASL_allow_missing_funcs read it and report an error when the
# function is called.  The constraint does not use it.

function nosuch;
function xexpy;

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, <= 2.5, := 0.7;

minimize o: nosuch(x, y) + x^2;

s.t. c1: xexpy(x, y) <= 100;

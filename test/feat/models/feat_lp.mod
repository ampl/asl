# A linear program with every kind of row and bound, an objective
# constant, integer variables and a dual start value.

var x >= 0.5, <= 2.5, := 1.3;
var y >= 0.5, := 0.7;
var z <= 2.5, := 1.9;
var u := 0.3;
var k integer >= 0, <= 9, := 4;
var b binary := 1;

minimize cost: 3*x - 2*y + z + 0.5*u + 4*k + b + 12.5;
maximize other: x + y;

s.t. range: -3 <= x + y - z <= 8;
s.t. eq:    u + 2*z + k = 8.1;
s.t. le:    x - z + b <= 9;
s.t. ge:    y + u + k >= -1;
s.t. free:  -Infinity <= x + b <= Infinity;

let range := 0.25;
let ge := -1.5;

# Suffixes of every kind (variables, constraints, objectives, the
# problem), integer and real, with values on some entities only; a
# logical constraint; two objectives.  "ux" is declared by no test
# program: it reaches a program only with ASL_keep_all_suffixes.

suffix iv integer IN;
suffix rv IN;
suffix priority integer IN;
suffix ic integer IN;
suffix rcn IN;
suffix io integer IN;
suffix ip integer IN;
suffix rp IN;
suffix ux IN;

var x{1..3} >= 0, <= 4, := 1;
var b{1..2} binary;
var z integer >= 0, <= 9, := 2;

minimize o1: sum{i in 1..3} x[i]^2 + z + b[1];
maximize o2: x[1] - b[2];

s.t. c{i in 1..3}: x[i]*z + b[1] >= i/2;
s.t. l: x[1] + x[2] + b[2] <= 7;
s.t. g: x[1] >= 1 or z <= 3;     # logical constraint

let x[2].iv := 7;  let z.iv := -3;  let b[2].iv := 1;
let x[1].rv := 0.25;  let x[3].rv := -1e20;  let b[1].rv := 3.5e-7;
let x[2].priority := 9;
let c[2].ic := 4;  let l.ic := 2;
let c[1].rcn := 1.5;  let l.rcn := -2.25;
let o2.io := 5;
let Initial.ip := 11;  let Initial.rp := 2.5;
let z.ux := 0.5;  let c[3].ux := -4;

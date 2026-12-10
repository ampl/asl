# A linear model with suffixes of every kind, for every reader including
# f_read (which takes linear models only).  "ux" is declared by no test
# program: it reaches a program only with ASL_keep_all_suffixes.

suffix iv integer IN;
suffix rv IN;
suffix ic integer IN;
suffix rcn IN;
suffix io integer IN;
suffix ip integer IN;
suffix rp IN;
suffix ux IN;

var x{1..3} >= 0, <= 4, := 1;
var n integer >= 0, <= 9, := 2;

minimize cost: sum{i in 1..3} i*x[i] + n;
maximize gain: x[1] - x[3];

s.t. row{i in 1..2}: x[i] + x[i+1] + n >= i;
s.t. cap: x[1] + 2*x[2] <= 7;

let x[3].iv := 2;  let n.iv := -8;
let x[2].rv := 1.75;  let n.rv := 1e-300;
let row[1].ic := 6;
let cap.rcn := 0.375;  let row[2].rcn := -1e10;
let cost.io := 3;  let gain.io := -1;
let Initial.ip := -5;  let Initial.rp := 0.1;
let x[1].ux := 7.5;  let row[1].ux := 2.5;  let gain.ux := 1;

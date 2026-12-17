# num_numberof_min: the counting operator as the first term of an objective.

var v {i in 1..2} >= 0.1, <= 5, := i;

minimize o: numberof 1 in ({i in 1..2} v[i]) + v[1]*v[2] + sin(v[2]);

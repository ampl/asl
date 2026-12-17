# num_count_min: the counting operator as the first term of an objective.

var v {i in 1..2} >= 0.1, <= 5, := i;

minimize o: count {i in 1..2} (v[i] > 1.5) + v[1]*v[2] + sin(v[2]);

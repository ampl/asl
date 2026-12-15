# Many distinct linear forms of two variables, each used twice with
# different scales (a chain of pipes or springs: the difference of
# neighbouring states in a loss and, doubled, in a bound), so that the
# partially separable readers keep many linear arguments in their hash
# tables and replace their uses by scaled copies.

param n := 120;

var q {1..n} >= -2, <= 2, := 0.001;

minimize loss: sum {i in 1..n-1} log(1 + (q[i+1] - q[i] + 0.01*i)^2)
    + sum {i in 1..n} 0.01*q[i]^2;

s.t. stretch {i in 1..n-1}: exp(2*q[i+1] - 2*q[i]) <= 3;
s.t. ends: q[1] + q[n] = 0.5;

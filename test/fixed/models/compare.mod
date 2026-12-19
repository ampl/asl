# Contributed by Sergei Bochkanov, 2026.
option presolve 0;
option substout 0;
option auxfiles 'rc';
var q >= 0 := 0;
var x := 2;
var y := 3;
minimize f: (q^0.7 + x)^2 + x*sqrt(q) + q^1.852 + x*y;
subject to c: x^2 + y^2 + q^1.852*x <= 20;
write 'g../nl/whole';
fix q := 0;
write 'g../nl/eliminated';

# min/max of plain variables and numbers, used only for its value (in
# floor, ceil) after a part with derivatives: solvers2 pfgh_read
# recorded it among the operations that the derivative passes visit,
# and the Hessian routines ended the program ("bad *o = 30" or "32");
# with the defined variable d, pfgh_read itself did ("in heswork").
var x := 1.3; var y := 2.1; var z := 0.7;
var d = sin(x*y) + floor(max(x, y, 0.5));
minimize o: sin(x*y) + floor(max(x, y, 0.5));
s.t. c1: (sin(x*y) + floor(max(x, y, 0.5)))*z <= 100;
s.t. c2: sin(x*y) + ceil(min(x, y, 5)) <= 100;
s.t. c3: x*y*floor(max(x, y, 0.5)) <= 100;
s.t. c4: sin(x*y) + floor(max(x, y)) <= 100;
s.t. c5: d*d <= 100;
s.t. c6: d*z <= 100;

# A power with a constant base (see drv_cpow_con) in the row before a
# row with an evaluation error at the start point (log at 0).  conval of
# both rows with want_deriv = 0 there writes 0 into the power's partial
# derivative and then ends at the error: jacval and congrd of the first
# row must not take that partial for one computed by an earlier conval
# of the first row alone (drvseq mode "conjac").

var x >= -4, <= 4, := 1;
var y >= 0, <= 4, := 0;

minimize o: y;

s.t. c0: 2^x + y <= 10;
s.t. c1: log(y) + x >= -5;

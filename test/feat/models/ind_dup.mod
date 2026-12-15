# The same linear combination, up to a factor and a constant, in many
# nonlinear terms (temperature corrections exp(a*(T - T0)) and
# (T - T0)^2 of several properties, driving forces x - y, ratios of the
# same sum): the pfgh readers share one linear argument between terms
# with different factors and constants.

var T >= 300, <= 400, := 350;
var Tw >= 280, <= 320, := 300;
var x >= 0.1, <= 0.9, := 0.4;
var y >= 0.1, <= 0.9, := 0.3;
var F >= 1, <= 5, := 2;

minimize o: exp(0.01*(T - Tw)) + (2*T - 2*Tw - 10)^2/1000
    + log(1 + (x - y)^2) + F*sin(0.02*(T - Tw + 5));

s.t. q1: F*(T - Tw) - 0.5*(x - y)*(T - Tw) <= 500;
s.t. q2: exp(-0.02*(Tw - T)) + (3*x - 3*y + 1)^2 <= 50;
s.t. q3: (T - Tw)/(F + x - y) + sqrt(1 + (T - Tw)^2/100) >= 1;
s.t. q4: cos(x - y) * exp(0.001*(T - Tw)) + F^2 <= 40;

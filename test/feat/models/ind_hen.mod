# Heat exchanger network (two exchangers and a heater): areas from the
# Chen approximation of the log mean temperature difference, area costs
# with power 0.6, the smallest temperature approach through min and
# max as defined variables, and an objective with several terms.

var th1 >= 320, <= 380, := 350;
var th2 >= 300, <= 340, := 330;
var tc1 >= 290, <= 310, := 300;
var tc2 >= 300, <= 350, := 325;
var Q1 >= 10, <= 200, := 80;
var Q2 >= 10, <= 200, := 60;
var Qh >= 0, <= 100, := 20;

param U1 := 0.8;
param U2 := 0.6;

var dt11 = 400 - tc2;
var dt12 = th1 - tc1;
var dt21 = th1 - tc1 + 5;
var dt22 = th2 - 290;
var lm1 = (dt11*dt12*(dt11 + dt12)/2)^(1/3);
var lm2 = (dt21*dt22*(dt21 + dt22)/2)^(1/3);
var A1 = Q1/(U1*lm1);
var A2 = Q2/(U2*lm2);
var appr = min(dt11, dt12, dt21, dt22);

minimize tac: 1000*A1^0.6 + 1000*A2^0.6 + 80*Qh
    + 5*max(0, 15 - appr)^2;

s.t. hot1: Q1 = 2*(400 - th1);
s.t. hot2: Q2 = 2*(th1 - th2);
s.t. cold: Q1 + Q2 + Qh = 3*(tc2 - 290) + 1.5*(tc1 - 290);
s.t. heat: tc2 - tc1 >= 5;
s.t. area: A1 + A2 <= 50;

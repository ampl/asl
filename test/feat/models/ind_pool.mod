# Pooling (Haverly type, refineries): bilinear quality balances with
# linear defined variables that hold constants and other defined
# variables, written out by AMPL as defined variables (linelim 0).

option linelim 0;

set S := 1..3;
set P := 1..2;
param qs {S};
param cs {S};
param qmax {P};
param pr {P};

var a {S} >= 0.1, <= 300, := 50;
var b {P} >= 0.1, <= 200, := 40;
var c {P} >= 0.1, <= 200, := 30;
var q >= 1, <= 3, := 2;

var poolin = a[1] + a[2] + 0.5;
var poolout = b[1] + b[2];
var prod {j in P} = b[j] + c[j];
var cost = sum {i in S} cs[i]*a[i] + 0.5*poolin;
var rev = sum {j in P} pr[j]*prod[j];

maximize profit: rev - cost - 0.001*poolin^2;

s.t. mass: poolin - 0.5 = poolout;
s.t. qual: q*poolout = qs[1]*a[1] + qs[2]*a[2];
s.t. spec {j in P}: q*b[j] + qs[3]*c[j] <= qmax[j]*prod[j];
s.t. third: c[1] + c[2] = a[3];
s.t. dem {j in P}: prod[j]*(1 + 0.001*poolin) <= 100*j;

data;

param qs := 1 3  2 1  3 2;
param cs := 1 6  2 16  3 10;
param qmax := 1 2.5  2 1.5;
param pr := 1 9  2 15;

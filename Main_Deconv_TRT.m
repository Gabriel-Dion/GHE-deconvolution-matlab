% Deconvolution Example
clearvars; close all; clc

% Import synthetic Data
load('Data.mat')
load('gRef.mat')

% Deconvolution algorithm
f = diff([0;Tin-Tout]);
T = Tout-Tout(1);
[g,TConv,Time,gOpt,Out,IterOut] = DeconvFct(f,T,50,1e-10,1e-20,[],[],true);

fprintf('Temperature RMSE: %1.3f [degC]\n',rms(TConv-T))
fprintf('STgF RMSE: %1.3f [-]\n',rms(g-gRef))

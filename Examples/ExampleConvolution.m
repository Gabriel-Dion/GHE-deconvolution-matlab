% Example of convolution on thermal response test data
clearvars; close all; clc
ProjectFolder = pwd../;
addpath([ProjectFolder,'Functions'])
addpath([ProjectFolder,'Data'])

% Import synthetic Data
load('Data.mat')
load('gRef.mat')

% Deconvolution algorithm
f = diff([0;Tin-Tout]);
T = Tout-Tout(1);
TConv = convFFT(f,gRef);

fprintf('Temperature RMSE: %1.3f [degC]\n',rms(TConv-T))

figure(1)
hold on
plot(TConv,'LineStyle','--','Color','r')
plot(T,'LineStyle','-','Color','k')
hold off
xlabel('Time step')
ylabel('Temperature (^oC)')
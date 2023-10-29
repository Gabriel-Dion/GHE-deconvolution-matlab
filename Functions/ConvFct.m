function [y] = ConvFct(f,g)
%_______________________________________________________________________________
% [y]=convFFT(f,g)
% Performs the non-circular convolution of functions f and g in the spectral
% domain using the fast Fourier transform and its inverse. The input signals are
% padded with zeros so that the total length of each signal is 2*n-1.
% The convolved signal is then cut to the length of the excitation function f.
%
% Inputs:
%   - f: Excitation function
%   - g: Transfer function of the studied system
%
% Output:
%   - Convolved signal with the same length as the excitation function
%_______________________________________________________________________________

% Initialization
nData = length(f);
Pad = 2*nData-1;

% Perform non-circular convolution in the spectral domain using padded signals
y = real(ifft(fft(f,Pad).*fft(g,Pad)));

% Cut the signal to the length of the excitation function
y = y(1:nData);

% Verification of the presence of complex or not a number in the output
if any(isnan(y),'all') || any(~isreal(y),'all')
    error('Presence of NaN or complex')
end
end

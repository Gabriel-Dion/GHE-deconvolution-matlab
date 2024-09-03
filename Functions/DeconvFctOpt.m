function [g,T,varargout] = DeconvFctOpt(t,f,TExp,varargin)
%_______________________________________________________________________________
% Optimization algorithm to perform deconvolution on the experimental data
% extracted from a TRT to recover a short-term g-function (STgF).The function
% computes the estimated STgF and the estimated convolved
% temperature variations.
%
% Inputs:
%   - t: Time array, starting at 0, with constant time step (see [1]) (s)
%   - f: Incremental perturbation function (see note [2] below) [degC, W, W/m]
%   - TExp: Experimental temperature variation (T_exp = T_out-T_0) [degC]
%   - [Optionnal Inputs]:
%       - n: Number of nodes (default: 35)
%       - OptimTol: Optimality tolerance for solver (default: 1e-6)
%       - StepTol: Step tolerance for solver (default: 1e-15)
%       - C: Choice of constraints (default: 2):
%           0: No constraint
%           1: Positivity
%           2: Positivity and negative derivative slope
%       - show_g_Ini: Display initial guess figure (default: false)
%       - show_g_End: Display final guess figure (default: false)
%
% Outputs:
%   - g: Interpolated estimated STgF obtained by deconvolution [-]
%   - T: Estimated convolved temperature variation (T_conv=f*ghat) [degC]
%   - [Optionnal Outputs]:
%       - Time: Computing time to converge [s]
%       - [Id,gOpt]: Node positions and optimized transfer function values
%       - Out: Output variables of the solver [-]
%       - IterOut: Optimization variables at each iteration [-]
%           - [Iteration,Time,fval,funccount]
%
% Notes:
% [1]: The inputs "f" and "TExp" must have constant time step for the
% deconvolution to work effectively. Otherwise, these vectors must be
% interpolated.
% [2]: The input "f" is the time derivative of the perturbation function, which
% can be $T_{in}-T_{out}$, $Q$ or $q$. The transfer function will be defined for
% the units of input used.
%
% Reference: Dion, G., Pasquier, P., & Marcotte, D. (2022). Deconvolution of
% experimental thermal response test data to recover short-term g-function.
% Geothermics, 100, 102302. https://doi.org/10.1016/j.geothermics.2021.102302
%
% Author: Gabriel Dion
% Date: 09-2024
% Version: 3.1.5
%_______________________________________________________________________________

% 0 - Data validation and initialization
tic;                                % Start timer
IterOut = [];                       % Iteration output of the optimizer

DataValidation(t,f,TExp)
[n,OptimTol,StepTol,C,show_g_Ini,show_g_End] = OptsValidation(varargin{:});

% 1 - Initial parameters
nData = length(TExp);               % Total number of time step
Idall = (1:nData)';                 % Numbered time step signal
f_fft = fft(f,2*nData-1);           % FFT of the incremental load function

% 2 - Define nodes positions
Id = SetNodes(nData,n);

% 3 - Compute the initial solution
g0 = Deconv0(Idall,f_fft,TExp);
g0Id = g0(Id);

% 4 - Weights for the multi-objective function
W = SetWeigth(g0,f_fft,TExp,nData); % Set weigths to 70, 15 and 15 %.

% 5 - Set linear inequality constraints and bounds
lb = zeros(n,1);                    % Lower bound: 0 for positivity constraint
[A,B] = ConstDeriv(t,Id,2);

% Note: Usually, the 2 constraints are best, but if bad results occurs after
% deconvolution, try with one constraint and no constraint in last resort.

% 6 - Set optimizer parameters
opts = optimoptions('fmincon');     % Choose the programming solver
opts.Algorithm = 'interior-point';  % Solving algorithm
opts.MaxFunctionEvaluations = Inf;  % Number of calculation before exiting
opts.MaxIterations = 1000;          % Number of iteration before exiting
opts.OptimalityTolerance = OptimTol; % Tolerance on the first-order optimality
opts.StepTolerance = StepTol;       % Termination tolerance
opts.ConstraintTolerance = 0;       % Tolerance on the constraint violation
opts.OutputFcn = {@IterFct};        % Custom function for certain variables
opts.Display = 'final-detailed';    % Display iteration progress symmary
opts.HonorBounds = true;            % Constraints respected at all iteration
opts.UseParallel = false;           % Use parallel computing

% 7 - Perform main minimization
[gOpt,~,~,Out] = fmincon(@(gIter) ObjFun(gIter,Id,Idall,f_fft,TExp,W),...
    g0Id,A,B,[],[],lb,[],[],opts);

% 8 - Final interpolation and convolution
g = pchip(Id,gOpt,Idall);           % Interpolation
T = ConvolutionFct(f_fft,g);        % Convolution

% 9 - Plot figures
if show_g_End == true
    PlotResults(t,Id,g,T,TExp,2)
end

if show_g_Ini == true
    PlotResults(t,Id,g0,ConvolutionFct(f_fft,g0),TExp,1)
end

% 10 - Output variables
    function [stop] = IterFct(~,OptVal,State)
        %_______________________________________________________________________________
        % Function that save some optimization output variable for each iteration
        % in a global variable.
        %_______________________________________________________________________________

        stop = false;   % Set output so that it never stops the iteration process.

        if strcmp(State,'iter')         % Store values at the end of an iteration.
            IterOut(OptVal.iteration+1,1) = OptVal.iteration; % Iteration number
            IterOut(OptVal.iteration+1,2) = toc;              % Iter time
            IterOut(OptVal.iteration+1,3) = OptVal.fval;      % Iter fval
            IterOut(OptVal.iteration+1,4) = OptVal.funccount; % Iter nFunc

        end
    end

Time = toc;
fprintf("Total deconvolution time: %2.2f [s]\n",Time)

varargout{1} = Time;
varargout{2} = [Id,gOpt];
varargout{3} = Out;
varargout{4} = IterOut;
end


%% Additional functions

function [y] = ConvolutionFct(f_fft,g)
%_______________________________________________________________________________
% Performs the non-circular convolution of the fft of f and g in the spectral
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
nData = length(g);
Pad = 2*nData-1;

% Perform non-circular convolution in the spectral domain using padded signals
y = real(ifft(f_fft.*fft(g,Pad)));

% Cut the signal to the length of the excitation function
y = y(1:nData);

% Verification of the presence of complex or not a number in the output
if any(isnan(y),'all') || any(~isreal(y),'all')
    error('Presence of NaN or complex')
end
end


function [EGlobal] = ObjFun(gIter,Id,Idall,f_fft,TExp,W)
%_______________________________________________________________________________
% [EGlobal] = ObjFun_ghat(gIter,Id,Idall,f,TExp,W)
% Computes the multi-objective function used in the deconvolution algorithm.
%
% Inputs:
%   - gIter: Iterated STgF [-]
%   - Id: Position of the nodes n0 to use in interpolation [-]
%   - Idall: Numerized time vector [-]
%   - f: Incremental temperature function [degC]
%   - TExp: Experimental temperature variation (T_exp=T_out-T_0) [degC]
%   - W: Structure of weights for the objective function [-]
%
% Output:
%   - EGlobal: Minimized objective function value [-]
%_______________________________________________________________________________

% 1 - Interpolation and derivatives
gInt = pchip(Id,gIter,Idall);

dgInt = diff([0;gInt]);
ddgInt = diff([0;gInt],2);

% 2 - Convolved temperatures
TConv = ConvolutionFct(f_fft,gInt);

% 3 - Objective function with weights
E = zeros(3,1);
E(1) = W{1}*rms(W{4}.*(TConv-TExp));    % T
E(2) = W{2}*rms(dgInt);                 % dg
E(3) = W{3}*rms(ddgInt);                % ddg

% 4 - Global value of the multi-objective function
EGlobal = sum(E);
end


function [Id] = SetNodes(nData,n0)
%_______________________________________________________________________________
% Function that sets the position of the nodes on the transfer function based on
% the number of nodes asked by the user.
%
% Inputs:
%   - nData: Total number of data in the input vectors [-]
%   - n: User defined number of nodes on the transfer function [-]
%
% Output:
%   - Id: A vector of length "n" of node positions on the transfer function [-]
%_______________________________________________________________________________

n_temp = n0-1;
Id = zeros(n0,1);

while true
    Id = unique(round(logspace(log10(1),log10(nData),n_temp)))';
    n = length(Id);

    if n == n0
        break
    else
        n_temp = n_temp+1;
    end
end
end


function [gIni] = Deconv0(Idall,f_fft,TExp)
%_______________________________________________________________________________
% [gIni] = ExpIntg0(f,Te)
% Function that use an exponential integral to generate a first approximation of
% the transfer function used in stationary convolution.
%
% Inputs:
%   - Idall: Numerized time vector [-]
%   - f: Incremental function that describes the test [-] or [degC]
%   - TExp: Experimental temperature variation [degC]
%
% Outputs:
%   - gIni: Short-term transfer function initial guess [-]
%_______________________________________________________________________________

% 1 - Define objective function
ObjFun = @(x) rms(ConvolutionFct(f_fft,(x(1)*expint(x(2)./Idall)))-TExp);

% 2 - Perform the optimization on 2 parameters
x0 = [1,1];
xOpt = fminsearch(@(x) ObjFun(x),x0);

% 3 - Compute the g0 using fitted parameters
gIni = real(xOpt(1)*expint(xOpt(2)./Idall));
end


function W = SetWeigth(g0,f_fft,TExp,nData)
%_______________________________________________________________________________
% Set the weights of each term of the objective function based on the weights
% obtained with the initial guess. The wanted weights are so that E(1)~70%,
% E(2)~15% and E(3)~15%.
%
% Inputs:
%   - g0: Initial guess of the transfer function [-]
%   - f: Incremental temperature function [degC]
%   - TExp: Experimental temperature variation (TExp = TOut-T0) [degC]
%
% Output:
%   - W: Weights of each term of the objective function to respect desired
%   proportion.
%_______________________________________________________________________________

% 0 - Define the proportion for each term
W0 = [0.7,0.15,0.15];

% 1 - Compute the initial transfer function derivatives
dg0 = diff([0;g0]);
ddg0 = diff([0;g0],2);

% 2 - Convolved temperatures
TConv = ConvolutionFct(f_fft,g0);

% 3 - Compute each weighted term of the multi-objective function to minimize
E = zeros(3,1);
E(1) = rms(TConv-TExp);
E(2) = rms(dg0);
E(3) = rms(ddg0);

% 4 - Set the objective function weights
PropIni = W0./sum(E);
W = num2cell(W0./PropIni);

% 5 - Set array weight
W{4} = [3*ones(round(nData*0.05),1);1*ones(round(nData*0.95),1)];
W{4} = W{4}(1:nData);
end


function [A,B] = ConstDeriv(t,Id,cnst)
%_______________________________________________________________________________
% [A,B] = NSConstDeriv1(nId)
% Set the linear inequality constraints for the problem Ax <= b used
% in single - deconvolution. The constraints are:
%   1. A positive first derivative constraint (strictly growing function).
%   2. A negative second derivative constraint after an inflexion point.
%
% Input:
%   - t: Time vector starting at 0, with constant time step (see [1]) [s]
%   - Id: Notes position on the transfer function [-]
%   - varargin:(optinal) Choice of constraints (default 2):
%       1: A positive first derivative constraint (strictly growing function).
%       2: A negative second derivative constraint after an inflexion point.
%
% Outputs:
%   - A: Linear inequality constraint matrix [MxN], where M is the
%       number of inequalities and N is the number of nodes (nId).
%   - B: Vector [Mx1] of constraints to respect.
%_______________________________________________________________________________

% 0 - Initial parameters
n = length(Id);

% 1 - First constraint: positive first derivative
    function [a1,b1] = const_1(Id, n)
        e = ones(n,1);
        h = diff([0;Id]);

        a1 = diag(-e)+diag(e(1:(n-1)),1);   % Matrix for first order derivative
        a1 = -a1(1:end-1,:)./h(1:end-1);    % Select the [N-1xN] size and correct with h
        b1 = zeros(n-1,1);                  % Vector to constrain the first derivative
    end

% 2 - Second constraint: negative second derivative on last section
    function [a2,b2] = const_2(t, Id, n)
        % 2.1 - Find time at around 3h of TRT
        if max(t) >= 3600*3                 % Find time at around 3h of TRT
            [~, IdNodes] = min(abs(3600*3-t(Id)));
        else
            IdNodes = 0;
        end

        % 2.2 - Construct the second derivative A2 and B2
        c = (Id(IdNodes+2:end-1)-Id(IdNodes+1:end-2))./...
            (Id(IdNodes+1:end-2)-Id(IdNodes:end-3));

        a2 = zeros(n-2-IdNodes,n);          % Preallocation
        for kk = 1:n-2-IdNodes              % Fill the matrix A2 with second derivative
            a2(kk,IdNodes+kk:IdNodes+kk+2) = [c(kk),-(1+c(kk)),1];
        end

        b2 = zeros(n-2-IdNodes,1);          % [Mx1] vector with M=N-2
    end

% 3 - Setting the output constraints depending on the choice wanted
if cnst == 2
    [a1, b1] = const_1(Id, n);
    [a2, b2] = const_2(t, Id, n);
    A = sparse([a1;a2]);
    B = sparse([b1;b2]);
elseif cnst == 1
    [a1, b1] = const_1(Id, n);
    A = sparse(a1);
    B = sparse(b1);
elseif cnst == 0
    A = [];
    B = [];
else
    error('Optionnal constraint input must be 0, 1 or 2.')
end

% 4 - Verification
if any(isnan(A),'all') || any(isnan(B),'all')
    error('Presence of NaN')
end
end


function DataValidation(t,f,TExp)
%_______________________________________________________________________________
% Validate the vectors lengths and their values.
%_______________________________________________________________________________

% Vectors of all the same length
if length(t) ~= length(f) || length(t) ~= length(TExp)
    error('Input values are not of the same length.')
end

% Imaginary value
if any(~isreal(f)) || any(~isreal(TExp))
    error('Input values contain imaginary data point.')
end

% NaN value
if any(isnan(f)) || any(isnan(TExp))
    warning('Input values contain NaN data point.')
end

% Infinity value
if any(isinf(f)) || any(isinf(TExp))
    error('Input values contain infiny data point.')
end
end


function [n,OptimTol,StepTol,C,show_g_Ini,show_g_End] = OptsValidation(varargin)
%_______________________________________________________________________________
% Validate the optionnal inputs.
%_______________________________________________________________________________

n = 30;
OptimTol = 1e-6;
StepTol = 1e-15;
C = 2;
show_g_Ini = false;
show_g_End = false;

if length(varargin) >= 1
    if ~isempty(varargin{1})
        if mod(varargin{1},2)==0 || mod(varargin{1},2)==1
            n = varargin{1};
        else
            error('Optional input "n" must be an integer [20->50].')
        end
    end
end

if length(varargin) >= 2
    if ~isempty(varargin{2})
        if isfloat(varargin{2})
            OptimTol = varargin{2};
        else
            error('Optional input "OptimTol" must be a float number.')
        end
    end
end

if length(varargin) >= 3
    if ~isempty(varargin{3})
        if isfloat(varargin{3})
            StepTol = varargin{3};
        else
            error('Optional input "StepTol" must be a float number.')
        end
    end
end

if length(varargin) >= 4
    if ~isempty(varargin{4})
        if mod(varargin{4},2)==0 || mod(varargin{4},2)==1
            C = varargin{4};
        else
            error('Optional input for constraints must be an integer [0->2].')
        end
    end
end

if length(varargin) >= 5
    if ~isempty(varargin{5})
        if islogical(varargin{5})
            show_g_Ini = varargin{5};
        else
            error('Optional input to show figure must be "true" or "false".')
        end
    end
end

if length(varargin) >= 6
    if ~isempty(varargin{6})
        if islogical(varargin{6})
            show_g_End = varargin{6};
        else
            error('Optional input to show figure must be "true" or "false".')
        end
    end
end

if length(varargin) >= 7
    error('Too many optional input arguments.')
end
end


function PlotResults(t,Id,g,TConv,T,numFig)
%_______________________________________________________________________________
% Plot the results of the deconvolution.
%
% Inputs:
%   - Id: Notes position on the transfer function [-]
%   - g: Transfer function [-]
%   - TConv: Convolved temperature variation [degC]
%   - T: Experimental temperature variation [degC]
%   - numFig: Number of the figure (1-Initial guess, 2-Final results) [-]
%_______________________________________________________________________________

figure(numFig)

subplot(2,1,1)

yyaxis left;
hold on
plot(t/(24*3600),g,'LineWidth',1.2,'Color','k',...
    'Marker','o','MarkerIndices',Id,'MarkerSize',3)

ax = gca; ax.FontName = 'Times'; ax.FontSize = 9;
ax.YMinorTick = 'on'; ax.XMinorTick = 'on';
ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k'; ax.XScale = 'log';

yyaxis right;
plot(t/(24*3600),diff([0;g]),'LineWidth',1.2,'Color','k','LineStyle','--')
hold off

xlabel('Time (days)','interpreter','latex');
yyaxis left; ylabel('$\hat{g}$ [-]','interpreter','latex')
yyaxis right; ylabel('$\hat{g}''$ [-]','interpreter','latex')
legend('$\hat{g}$','$\hat{g}$''',...
    'location','best','fontsize',9,'fontname','Times','interpreter','latex')
box on; ax = gca; ax.FontName = 'Times'; ax.FontSize = 9;
ax.YMinorTick = 'on'; ax.XMinorTick = 'on';
ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
ax.XScale = 'log'; ax.YScale = 'log';

subplot(2,1,2)

hold on
plot(t/(24*3600),T,'LineWidth',1,'Color','k','LineStyle','-')
plot(t/(24*3600),TConv,'LineWidth',1.2,'Color','b')
hold off

xlabel('Time (days)','interpreter','latex');
ylabel('$T_{out}-T_0$ [$^\circ$C]','interpreter','latex')
legend('Experimental','Convolved',...
    'location','best','fontsize',9,'fontname','Times','interpreter','latex')
box on; ax = gca; ax.FontName = 'Times'; ax.FontSize = 9;
ax.YMinorTick = 'on'; ax.XMinorTick = 'on';
end

function [g,T,varargout] = DeconvFct(f,TExp,varargin)
%_______________________________________________________________________________
% [g,TConv,varargout] = Deconv(f,Texp,varargin)
% Optimization algorithm to perform deconvolution on the experimental data
% extracted from a TRT to recover a short-term g-function (STgF).The function
% computes the estimated STgF and the estimated convolved
% temperature variations.
%
% Inputs:
%   - f: Incremental perturbation function (see note [2] below) [degC, W, W/m]
%   - TExp: Experimental temperature variation (T_exp = T_out-T_0) [degC]
%   - varargin: [optionnal] Optimality and Step tolerances [-]
%   - [Optionnal Inputs]:
%       - n: Number of nodes (default: 30)
%       - OptimTol: Optimality tolerance for solver (default: 1e-6)
%       - StepTol: Step tolerance for solver (default: 1e-10)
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
% Date: 08-2023
% Version: 3.0.2
%_______________________________________________________________________________

%% 0 - Initialization
tic;                                % Start timer
nData = length(TExp);               % Total number of time step
Idall = (1:nData)';                 % Numbered time step signal
IterOut = [];                     % Iteration output of the optimizer

% Inputs validation
DataValidation(f,TExp)
[n,OptimTol,StepTol,C,show_g_Ini,show_g_End] = OptsValidation(varargin{:});

%% 1 - Initial guess

% 1.1 - Anchor points specification
Id = SetNodes(nData,n);

% 1.2 - Initial STgF guess with sequential matrix inversion and fit to an ILS
g0 = ExpIntg0(f,TExp);
g0Id = g0(Id);

% 1.3 - [Temporary] Verification of the initial guess
if show_g_Ini == true
    PlotResults(g0,convFFT(f,g0),TExp,1)
end

%% 2 - Set the solver parameters

% 2.1 - Lower and upper bounds
lb = zeros(n,1);                    % Lower bound: 0 for positivity constraint

% 2.2 - Linear inequality constraint for positive STgF first derivative
if C == 0
    A = []; B = [];                 % No constraint
elseif C == 1
    [A,B] = ConstDeriv(Id,1);       % Positivity and negative second derivative
elseif C == 2
    [A,B] = ConstDeriv(Id,2);       % Positivity
else
    error('Optionnal input for constraints must be 0, 1 or 2.')
end

% Note: Usually, the 2 constraints are best, but if bad results occurs after
% deconvolution, try with one constraint and no constraint in last resort.

%% 3 - Weights for the multi-objective function
W.T = 1;                            % Weight for T
W.dg = 10;                          % Weight for dg
W.ddg = 100;                        % Weight for ddg

% Weight vector for T
W.TA = [3*ones(round(nData*0.05),1);1*ones(round(nData*0.95),1)];
W.TA = W.TA(1:nData);

%% 4 - Inversion solver

% 4.1 - Set the solver options
opts = optimoptions('fmincon');     % Choose the programming solver
opts.Algorithm = 'interior-point';  % Solving algorithm
opts.MaxFunctionEvaluations = Inf;  % Number of calculation before exiting
opts.MaxIterations = 1000;          % Number of iteration before exiting
opts.OptimalityTolerance = OptimTol; % Tolerance on the first-order optimality
opts.StepTolerance = StepTol;       % Termination tolerance
opts.ConstraintTolerance = 0;       % Tolerance on the constraint violation
opts.OutputFcn = {@IterFct};        % Custom function for certain variables
opts.Display = 'final-detailed';    % Display iteration progress symmary
opts.UseParallel = true;            % Use parallel computing
opts.HonorBounds = true;            % Constraints respected at all iteration

% 4.2 - Do the minimization process
[gOpt,~,~,Out] = fmincon(@(gIter) ObjFun_ghat(gIter,Id,Idall,f,TExp,W),...
    g0Id,A,B,[],[],lb,[],[],opts);

%% 5 - Interpolation and final convolution

% 5.1 - Interpolation
gOpt(1) = 0;                        % Manual correction
g = pchip(Id,gOpt,Idall);

% 5.2 - Convolved temperature variations using the estimated STgF (gHat)
T = convFFT(f,g);

% 5.3 - Plot final temperature and STgF
if show_g_End == true
    PlotResults(g,T,TExp,2,Id)
end

%% 6 - Nested function for iteration outputs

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

%% 7 - Output variable
Time = toc;
fprintf("Total optimization time: %2.2f [s]\n",Time)

varargout{1} = Time;
varargout{2} = [Id,gOpt];
varargout{3} = Out;
varargout{4} = IterOut;

end


%% Additional functions


function [EGlobal] = ObjFun_ghat(gIter,Id,Idall,f,TExp,W)
%_______________________________________________________________________________
% [EGlobal] = ObjFun_ghat(gIter,Id,Idall,f,TExp,W)
% Computes the multi-objective function used in the deconvolution algorithm.
%
% Inputs:
%   - gIter: Iterated STgF [-]
%   - Id: Position of the nodes n0 to use in interpolation [-]
%   - Idall: Numerized time vector [-]
%   - f: Incremental temperature function [^oC]
%   - TExp: Experimental temperature variation (T_exp=T_out-T_0) [^oC]
%   - W: Structure of weights for the objective function [-]
%
% Output:
%   - EGlobal: Minimized objective function value [-]
%_______________________________________________________________________________

% 1 - Interpolation the STgF to the same length of the time vector
gInt = pchip(Id,gIter,Idall);

% 2 - Compute the derivatives of the STgF
dgInt = diff([0;gInt]);             % First derivative
ddgInt = diff([0;gInt],2);          % Second derivative

% 3 - Calculate the convolved temperature variation and partial autocorrelation
TConv = convFFT(f,gInt);            % Convolve temperature

% 4 - Compute each weighted term of the multi-objective function to minimize
E(1) = W.T*rms(W.TA.*(TConv-TExp)); % T
E(2) = W.dg*rms(dgInt);             % dg
E(3) = W.ddg*rms(ddgInt);           % ddg

% 5 - Global value of the multi-objective function to minimize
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


function [gIni] = ExpIntg0(f,Te)
%_______________________________________________________________________________
% [gIni] = ExpIntg0(f,Te)
% Function that use an exponential integral to generate a first approximation of
% the transfer function used in stationary convolution.
%
% Inputs:
%   - f: Incremental function that describes the test [-] or [degC]
%   - Te: Experimental temperature variation [degC]
%
% Outputs:
%   - gIni: Short-term transfer function initial guess [-]
%_______________________________________________________________________________

% Vectors of all the same length
if length(f) ~= length(Te)
    error('Input values are not of the same length.')
end

% Initial values to the optimization
Idall = (1:length(Te))';
x0 = [1,1];

% Objective function as the norm l2 of the residual
ObjFun = @(x) rms(convFFT(f,(x(1)*expint(x(2)./Idall)))-Te);

% Performing the minimization of 2 parameters
xOpt = fminsearch(@(x) ObjFun(x),x0);

% Compute the g0 using fitted parameters
gIni = real(xOpt(1)*expint(xOpt(2)./Idall));

% Verification of the presence of complex or not a number in the output
if any(isnan(gIni),'all')
    error('Presence of NaN')
end
end


function [y] = convFFT(f,g)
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


function [A,B] = ConstDeriv(Id,varargin)
%_______________________________________________________________________________
% [A,B] = NSConstDeriv1(nId)
% Set the linear inequality constraints for the problem Ax <= b used
% in single - deconvolution. The constraints are:
%   1. A positive first derivative constraint (strictly growing function).
%   2. A negative second derivative constraint after an inflexion point.
%
% Input:
%   - Id: Notes position on the transfer function [-]
%
% Outputs:
%   - A: Linear inequality constraint matrix [MxN], where M is the
%       number of inequalities and N is the number of nodes (nId).
%   - B: Vector [Mx1] of constraints to respect.
%_______________________________________________________________________________

n = length(Id);

% 1 - First constraint: positive first derivative

% Vector to set matrix A
e = ones(n,1);
h = diff([0;Id]);

% Setting the linear inequality equation
A1 = diag(-e)+diag(e(1:(n-1)),1); % Matrix for first order derivative
A1 = -A1(1:end-1,:)./h(1:end-1);    % Select the [N-1xN] size and correct with h
B1 = zeros(n-1,1);                % Vector to constrain the first derivative

% 2 - Second constraint: negative second derivative on last section
[~,IdNodes] = min(abs(300-Id));     % Find at around 3h of TRT

A2 = zeros(n-2-IdNodes,n);      % Preallocation
for kk = 1:n-2-IdNodes            % Fill the matrix A2 with second derivative
    c = (Id(IdNodes+kk+1)-Id(IdNodes+kk))/...
        (Id(IdNodes+kk)-Id(IdNodes+kk-1));
    A2(kk,IdNodes+kk-1:IdNodes+kk+1) = [c,-(1+c),1];
end

B2 = zeros(n-2-IdNodes,1);        % [Mx1] vector with M=N-2

% 3 - Setting the output constraints depending on the choice wanted
if varargin{1} == 1
    A = sparse(A1);
    B = sparse(B1);
elseif varargin{1} == 2
    A = sparse([A1;A2]);
    B = sparse([B1;B2]);
else
    error('Optionnal constraint input must be 1 or 2.')
end

% 4 - Verification
if any(isnan(A),'all') || any(isnan(B),'all')
    error('Presence of NaN')
end
end


function DataValidation(f,TExp)
%_______________________________________________________________________________
% Validate the vectors lengths and their values.
%_______________________________________________________________________________

% Vectors of all the same length
if length(f) ~= length(TExp)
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
StepTol = 1e-10;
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


function PlotResults(g,TConv,T,numFig)
%_______________________________________________________________________________
% Plot the results of the deconvolution.
%
% Inputs:
%   - g: Transfer function [-]
%   - TConv: Convolved temperature variation [degC]
%   - T: Experimental temperature variation [degC]
%   - numFig: Number of the figure (1-Initial guess, 2-Final results) [-]
%_______________________________________________________________________________

figure(numFig)

subplot(2,1,1)

yyaxis left;
hold on
if isempty(varargin)
    plot(g,'LineWidth',1.2,'Color','k')
else
    plot(g,'LineWidth',1.2,'Color','k','Marker','o','MarkerIndices',varargin{1})
end

ax = gca; ax.FontName = 'Times'; ax.FontSize = 9;
ax.YMinorTick = 'on'; ax.XMinorTick = 'on';
ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k'; ax.XScale = 'log';

yyaxis right;
plot(diff([0;g]),'LineWidth',1.2,'Color','k','LineStyle','--')
hold off

xlabel('Time steps','interpreter','latex');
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
plot(T,'LineWidth',1,'Color','k','LineStyle','-')
plot(TConv,'LineWidth',1.2,'Color','b')
hold off

xlabel('Time steps','interpreter','latex');
ylabel('$T_{out}-T_0$ [$^\circ$C]','interpreter','latex')
legend('Convolved','Experimental',...
    'location','best','fontsize',9,'fontname','Times','interpreter','latex')
box on; ax = gca; ax.FontName = 'Times'; ax.FontSize = 9;
ax.YMinorTick = 'on'; ax.XMinorTick = 'on';
end

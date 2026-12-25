% script_test_fcn_AVAR_mseMA
% Tests the function: fcn_AVAR_mseMA

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_mseMA
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: error of a moving average that follows a random walk
powerSpectralDensity  = 0.0004;           % white noise [unit^2 s]
randomWalkCoefficient = 0.02;             % random walk [unit/sqrt(s)]
windowLength          = 50;               % [samples]
samplingInterval      = 1/50;             % [s]
noiseModel            = 1;                % 1: the random walk is the true signal

meanSquaredError = fcn_AVAR_mseMA(powerSpectralDensity, randomWalkCoefficient, windowLength, samplingInterval, noiseModel);

assert(isscalar(meanSquaredError));
assert(abs(meanSquaredError-(0.0004+0.0004/3)) < 1e-12);

%% TEST cases: figures start with 2
%% TEST case 20001: within 1 percent of the exact error, both noise models
psd = 0.0004; rwc = 0.02; dt = 1/50;
timeStep = 500;                           % the sample at which model 2 is checked
for M = [1 2 10 100]
    % Model 1: the average lags behind the walk by 0, 1, ... M-1 steps
    exact  = psd/(M*dt) + rwc^2*dt*sum(((1:M-1)/M).^2);
    actual = fcn_AVAR_mseMA(psd,rwc,M,dt,1);
    assert(abs(actual/exact-1) < 0.01);

    % Model 2: a constant is the true signal, so the whole walk is error
    weightOfEachStep = min(1,(timeStep:-1:1)/M);
    exact  = psd/(M*dt) + rwc^2*dt*sum(weightOfEachStep.^2);
    actual = fcn_AVAR_mseMA(psd,rwc,M,dt,2,timeStep*dt);
    assert(abs(actual/exact-1) < 0.01);
end

%% TEST case 20002: model 2 gives one value per time
errors = fcn_AVAR_mseMA(psd,rwc,1,dt,2,(1:5)');
assert(isequal(size(errors),[5 1]));
assert(all(diff(errors)>0));

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The window length must be a positive integer
    fcn_AVAR_mseMA(psd,rwc,0,dt,1);
end

%% Functions follow
% (none)

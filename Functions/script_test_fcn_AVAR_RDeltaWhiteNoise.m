% script_test_fcn_AVAR_RDeltaWhiteNoise
% Tests the function: fcn_AVAR_RDeltaWhiteNoise

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_RDeltaWhiteNoise
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: autocorrelation at lag 0
powerSpectralDensity = 0.0004;            % white noise [unit^2 s]
listOfIntervals      = [1; 2; 4];         % correlation intervals [samples]
lag                  = 0;                 % [samples]
samplingInterval     = 1/50;              % [s]

R_delta = fcn_AVAR_RDeltaWhiteNoise(powerSpectralDensity, listOfIntervals, lag, samplingInterval);

% At lag 0 it is twice the AVAR, which is density over correlation time
expected = 2*powerSpectralDensity./(listOfIntervals*samplingInterval);
assert(isequal(size(R_delta),[3 1]));
assert(max(abs(R_delta-expected)) < 1e-12);

%% TEST cases: figures start with 2
%% TEST case 20001: same answer as the exact sum of weights, at every lag
% The difference of two averages is a weighted sum of noise samples
psd = 0.0004; dt = 1/50;
for m = [1 2 8 32]
    weights = [ones(1,m) -ones(1,m)]/m;
    for lag = 0:2*m+1
        shared = max(0,2*m-lag);          % samples that both differences use
        expected = (psd/dt)*sum(weights(1:shared).*weights(2*m-shared+1:2*m));
        actual   = fcn_AVAR_RDeltaWhiteNoise(psd,m,lag,dt);
        assert(abs(actual-expected) < 1e-12);
    end
end

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The lag must be a non-negative integer
    fcn_AVAR_RDeltaWhiteNoise(psd,[1;2],-1,dt);
end

%% Functions follow
% (none)

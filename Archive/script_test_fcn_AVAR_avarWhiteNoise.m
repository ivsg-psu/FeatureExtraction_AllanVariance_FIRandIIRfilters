% script_test_fcn_AVAR_avarWhiteNoise
% Tests the function: fcn_AVAR_avarWhiteNoise

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_avarWhiteNoise
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: AVAR of white noise falls as 1 over the time
figNum = 10001;
powerSpectralDensity  = 0.0004;           % white noise [unit^2 s]
listOfCorrelationTime = [0.02; 0.2; 2];   % [s]

allanVariance = fcn_AVAR_avarWhiteNoise(powerSpectralDensity, listOfCorrelationTime, figNum);

assert(isequal(size(allanVariance),[3 1]));
assert(max(abs(allanVariance-[0.02; 0.002; 0.0002])) < 1e-12);
assert(isscalar(findall(groot,'Type','figure','Number',figNum)));

%% TEST cases: figures start with 2
%% TEST case 20001: agrees with simulated white noise
rng(1);
dt = 1/50;
listOfIntervals = 2.^(0:6)';
simulated = fcn_AVAR_generateWhiteNoise(0.0004,1/dt,2^18);
estimated = fcn_AVAR_favar([simulated; 0],listOfIntervals);
assert(max(abs(estimated./fcn_AVAR_avarWhiteNoise(0.0004,listOfIntervals*dt)-1)) < 0.05);

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The density must be positive
    fcn_AVAR_avarWhiteNoise(-1,[1;2]);
    %% KNOWN PROBLEM: decreasing times should be refused, but are accepted
    % The error text of the input check says "increasing"; the check does not
    % test it. Reported to AllanVarianceClassLibrary.
    fcn_AVAR_avarWhiteNoise(1,[2;1]);
end

%% Functions follow
% (none)

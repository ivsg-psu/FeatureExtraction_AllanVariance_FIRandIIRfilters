% script_test_fcn_AVAR_generateRandomWalk
% Tests the function: fcn_AVAR_generateRandomWalk

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_generateRandomWalk
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: ten seconds of random walk
figNum = 10001;
rng(1);
randomWalkCoefficient = 0.02;             % [unit/sqrt(s)]
samplingFrequency     = 50;               % [Hz]
numberOfTimeSteps     = 500;

[randomWalk, whiteNoise] = fcn_AVAR_generateRandomWalk(randomWalkCoefficient, samplingFrequency, numberOfTimeSteps, figNum);

assert(isequal(size(randomWalk),[500 1]));
assert(isequal(size(whiteNoise),[500 1]));
assert(isscalar(findall(groot,'Type','figure','Number',figNum)));

%% TEST cases: figures start with 2
%% TEST case 20001: the walk is the running sum of the noise times the time step
rng(1);
[randomWalk,whiteNoise] = fcn_AVAR_generateRandomWalk(0.02,50,1000);
assert(max(abs(randomWalk-cumsum(whiteNoise/50))) < 1e-12);

%% TEST case 20002: the variance of a step is coefficient squared times time step
rng(1);
randomWalk = fcn_AVAR_generateRandomWalk(0.02,50,2^18);
assert(abs(var(diff(randomWalk))/(0.02^2/50)-1) < 0.02);

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The sampling frequency must be positive
    fcn_AVAR_generateRandomWalk(1,0,10);
end

%% Functions follow
% (none)

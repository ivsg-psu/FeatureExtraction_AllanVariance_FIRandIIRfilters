% script_test_fcn_AVAR_avarRandomWalk
% Tests the function: fcn_AVAR_avarRandomWalk

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_avarRandomWalk
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: AVAR of a random walk grows with the time
figNum = 10001;
randomWalkCoefficient = 0.3;              % random walk [unit/sqrt(s)]
listOfCorrelationTime = [1; 10; 100];     % [s]

allanVariance = fcn_AVAR_avarRandomWalk(randomWalkCoefficient, listOfCorrelationTime, figNum);

assert(isequal(size(allanVariance),[3 1]));
assert(max(abs(allanVariance-[0.03; 0.3; 3])) < 1e-12);
assert(isscalar(findall(groot,'Type','figure','Number',figNum)));

%% TEST cases: figures start with 2
%% TEST case 20001: agrees with a simulated random walk
% From 8 samples on: at shorter intervals, sampled data differs from the
% continuous random walk of the formula (at 1 sample, by a third).
rng(1);
dt = 1/50;
listOfIntervals = 2.^(0:6)';
simulated  = fcn_AVAR_generateRandomWalk(0.02,1/dt,2^18);
estimated  = fcn_AVAR_favar([simulated; 0],listOfIntervals);
calculated = fcn_AVAR_avarRandomWalk(0.02,listOfIntervals*dt);
assert(max(abs(estimated(4:end)./calculated(4:end)-1)) < 0.1);

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The coefficient must be positive
    fcn_AVAR_avarRandomWalk(-1,[1;2]);
end

%% Functions follow
% (none)

% script_test_fcn_AVAR_RDeltaRandomWalk
% Tests the function: fcn_AVAR_RDeltaRandomWalk

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_RDeltaRandomWalk
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: autocorrelation at lag 0
randomWalkCoefficient = 0.02;             % random walk [unit/sqrt(s)]
listOfIntervals       = [1; 2; 4];        % correlation intervals [samples]
lag                   = 0;                % [samples]
samplingInterval      = 1/50;             % [s]

R_delta = fcn_AVAR_RDeltaRandomWalk(randomWalkCoefficient, listOfIntervals, lag, samplingInterval);

% At lag 0 it is twice the AVAR of a continuous random walk
expected = 2*(randomWalkCoefficient^2/3)*listOfIntervals*samplingInterval;
assert(isequal(size(R_delta),[3 1]));
assert(max(abs(R_delta-expected)) < 1e-12);

%% TEST cases: figures start with 2
%% TEST case 20001: close to the exact sum for sampled data, at every lag
% The function treats the random walk as continuous. Sampled data differs
% from that at short intervals: at 1 sample by a third, at m samples by
% about 1/(2 m^2). So this test starts at 8 samples.
rwc = 0.02; dt = 1/50;
for m = [8 16 32 64]
    weights = conv([ones(1,m) -ones(1,m)]/m,ones(1,2*m));   % on each walk step
    weights = weights(1:2*m);
    atLagZero = (rwc^2*dt)*sum(weights.^2);
    for lag = 0:2*m+1
        shared = max(0,2*m-lag);
        expected = (rwc^2*dt)*sum(weights(1:shared).*weights(2*m-shared+1:2*m));
        actual   = fcn_AVAR_RDeltaRandomWalk(rwc,m,lag,dt);
        assert(abs(actual-expected) < atLagZero/(1.9*m^2));
    end
end

%% TEST case 20002: zero when the two differences share no samples
assert(fcn_AVAR_RDeltaRandomWalk(rwc,4,8,dt)==0);
assert(fcn_AVAR_RDeltaRandomWalk(rwc,4,20,dt)==0);

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The coefficient must be positive
    fcn_AVAR_RDeltaRandomWalk(-1,[1;2],0,dt);
end

%% Functions follow
% (none)

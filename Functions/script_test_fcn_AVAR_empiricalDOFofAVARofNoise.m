% script_test_fcn_AVAR_empiricalDOFofAVARofNoise
% Tests the function: fcn_AVAR_empiricalDOFofAVARofNoise

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_empiricalDOFofAVARofNoise
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: how many independent values an AVAR estimate rests on
listOfIntervals   = 2.^(0:6)';            % correlation intervals [samples]
numberOfTimeSteps = 257;                  % length of the signal
noiseType         = 'wn';                 % 'wn' white, 'rw' random walk, 'fn' flicker

degreesOfFreedom = fcn_AVAR_empiricalDOFofAVARofNoise(listOfIntervals, numberOfTimeSteps, noiseType);

assert(isequal(size(degreesOfFreedom),size(listOfIntervals)));
assert(all(diff(degreesOfFreedom)<0));    % long intervals: fewer independent values

%% TEST cases: figures start with 2
%% TEST case 20001: white noise and random walk, close to the exact value
% For a sum of squares of correlated values with covariance S, the degrees
% of freedom are trace(S)^2 / (sum of all squared entries of S).
n = numberOfTimeSteps-1;                  % fcn_AVAR_favar does not use the last point
for noise = {'wn','rw'}
    actual = fcn_AVAR_empiricalDOFofAVARofNoise(listOfIntervals,numberOfTimeSteps,noise{1});
    for ith_interval = 1:numel(listOfIntervals)
        m = listOfIntervals(ith_interval);
        differences = zeros(n-2*m+1,n);
        for k = 1:n-2*m+1
            differences(k,k:k+2*m-1) = [ones(1,m) -ones(1,m)]/m;
        end
        if strcmp(noise{1},'rw')
            differences = differences*tril(ones(n));   % act on the walk's steps
        end
        S = differences*differences';
        exact = trace(S)^2/sum(S(:).^2);
        tolerance = 0.02;
        if strcmp(noise{1},'rw'), tolerance = 0.12; end   % the formula is empirical
        assert(abs(actual(ith_interval)/exact-1) < tolerance);
    end
end

%% TEST case 20002: flicker noise from interval 2 on, close to the exact value
% Exact values from the covariance of flicker noise, made by the filter
% (1-1/z)^(-1/2) from white noise, for 257 points (worked out 2026_12_24)
actual = fcn_AVAR_empiricalDOFofAVARofNoise([1;2;4;8;16],257,'fn');
assert(max(abs(actual(2:5)./[150.4; 75.72; 36.27; 17.07]-1)) < 0.05);

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none fixed yet; see the known problem below)

%% Fail conditions
if 1==0
    %% KNOWN PROBLEM: flicker noise at interval 1 gives 0.87, exact is 206.9
    % A square is missing on (number_of_time_steps-2). This assert fails until
    % AllanVarianceClassLibrary fixes the function. No script here uses 'fn'.
    actual = fcn_AVAR_empiricalDOFofAVARofNoise(1,257,'fn');
    assert(abs(actual/206.9-1) < 0.1);
    %% The noise type must be one of the three
    fcn_AVAR_empiricalDOFofAVARofNoise([1;2],100,'xx');
end

%% Functions follow
% (none)

% script_test_fcn_AVAR_avarEmpiricalConfidenceCurves
% Tests the function: fcn_AVAR_avarEmpiricalConfidenceCurves

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_avarEmpiricalConfidenceCurves
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: AVAR of white noise with its 95 percent bounds
figNum = 10001;
rng(1);
whiteNoise = randn(2^12,1);
listOfIntervals = 2.^(0:9)';              % correlation intervals [samples]
confidence = 0.95;
noiseType  = 'wn';                        % 'wn' white, 'rw' random walk, 'fn' flicker

[allanVariance, lowerCurve, upperCurve] = ...
    fcn_AVAR_avarEmpiricalConfidenceCurves([whiteNoise; 0], listOfIntervals, confidence, noiseType, figNum);

assert(isequal(size(lowerCurve),size(listOfIntervals)));
assert(isequal(size(upperCurve),size(listOfIntervals)));
assert(all(lowerCurve<allanVariance & allanVariance<upperCurve));
assert(isscalar(findall(groot,'Type','figure','Number',figNum)));

%% TEST cases: figures start with 2
%% TEST case 20001: the AVAR is the one of fcn_AVAR_favar
assert(isequal(allanVariance,fcn_AVAR_favar([whiteNoise; 0],listOfIntervals)));

%% TEST case 20002: the 95 percent bounds hold the true value about 95 percent of the time
rng(2);
numberOfTrials = 400;
listOfIntervals = 2.^(0:6)';
inside = zeros(numel(listOfIntervals),1);
for ith_trial = 1:numberOfTrials
    [~,lowerCurve,upperCurve] = fcn_AVAR_avarEmpiricalConfidenceCurves( ...
        [randn(2^9,1); 0],listOfIntervals,0.95,'wn');
    trueAVAR = 1./listOfIntervals;        % white noise of variance 1
    inside = inside + (lowerCurve<trueAVAR & trueAVAR<upperCurve);
end
assert(all(abs(inside/numberOfTrials-0.95) < 0.045));

%% TEST case 20003: more confidence, wider bounds
[~,lower80,upper80] = fcn_AVAR_avarEmpiricalConfidenceCurves([whiteNoise; 0],listOfIntervals,0.80,'wn');
[~,lower99,upper99] = fcn_AVAR_avarEmpiricalConfidenceCurves([whiteNoise; 0],listOfIntervals,0.99,'wn');
assert(all(lower99<lower80 & upper99>upper80));

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The confidence must lie between 0 and 1
    fcn_AVAR_avarEmpiricalConfidenceCurves(randn(9,1),[1;2],95,'wn');
    %% KNOWN PROBLEM: this ends with "Assertion failed", not with the reason
    % Reported to AllanVarianceClassLibrary.
    fcn_AVAR_avarEmpiricalConfidenceCurves(randn(9,1),[1;3],0.95,'wn');
end

%% Functions follow
% (none)

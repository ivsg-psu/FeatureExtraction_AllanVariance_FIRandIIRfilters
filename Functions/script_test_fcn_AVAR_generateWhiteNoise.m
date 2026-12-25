% script_test_fcn_AVAR_generateWhiteNoise
% Tests the function: fcn_AVAR_generateWhiteNoise

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_generateWhiteNoise
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: ten seconds of white noise
figNum = 10001;
rng(1);
powerSpectralDensity = 0.0004;            % [unit^2 s]
samplingFrequency    = 50;                % [Hz]
numberOfTimeSteps    = 500;

whiteNoise = fcn_AVAR_generateWhiteNoise(powerSpectralDensity, samplingFrequency, numberOfTimeSteps, figNum);

assert(isequal(size(whiteNoise),[500 1]));
assert(isscalar(findall(groot,'Type','figure','Number',figNum)));

%% TEST cases: figures start with 2
%% TEST case 20001: mean 0, variance density times frequency, no memory
rng(1);
whiteNoise = fcn_AVAR_generateWhiteNoise(0.0004,50,2^18);
assert(abs(var(whiteNoise)/(0.0004*50)-1) < 0.02);
assert(abs(mean(whiteNoise)) < 5*sqrt(0.02/2^18));
neighbours = corrcoef(whiteNoise(1:end-1),whiteNoise(2:end));
assert(abs(neighbours(1,2)) < 0.01);

%% TEST case 20002: the same seed gives the same noise
rng(5); first  = fcn_AVAR_generateWhiteNoise(1,1,10);
rng(5); second = fcn_AVAR_generateWhiteNoise(1,1,10);
assert(isequal(first,second));

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The number of steps must be a positive integer
    fcn_AVAR_generateWhiteNoise(1,1,2.5);
end

%% Functions follow
% (none)

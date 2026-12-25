% script_test_fcn_AVAR_avarFIR
% Tests the function: fcn_AVAR_avarFIR

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_avarFIR
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: AVAR of the output of a low-pass FIR filter
figNum = 10001;
powerSpectralDensity  = 0.0004;           % white noise [unit^2 s]
randomWalkCoefficient = 0.02;             % random walk [unit/sqrt(s)]
listOfIntervals  = 2.^(0:12)';            % correlation intervals [samples]
filterOrder      = 10;
filterWeights    = fir1(filterOrder,0.25);
samplingInterval = 1/50;                  % [s]
noiseModel       = 0;                     % 0: AVAR of the filter's output

allanVariance = fcn_AVAR_avarFIR(powerSpectralDensity, randomWalkCoefficient, ...
    listOfIntervals, filterOrder, filterWeights, samplingInterval, noiseModel, figNum);

assert(isequal(size(allanVariance),size(listOfIntervals)));
assert(all(allanVariance>0));
assert(isscalar(findall(groot,'Type','figure','Number',figNum)));

%% TEST cases: figures start with 2
%% TEST case 20001: same answer as the exact sum over the noise samples
% The AVAR is half the variance of the difference of two neighbouring
% averages. That difference is a weighted sum of independent noise samples,
% so its variance is the sum of the squared weights.
psd = 0.0004; rwc = 0.02; dt = 1/50;
listOfIntervals = 2.^(0:6)';
for filterOrder = [1 10 50]
    weights = fir1(filterOrder,0.25);
    for noiseModel = 0:2
        expected = fcn_INTERNAL_exactAVAR(psd,rwc,listOfIntervals,weights,dt,noiseModel);
        actual   = fcn_AVAR_avarFIR(psd,rwc,listOfIntervals,filterOrder,weights,dt,noiseModel);
        % 0.5 percent: the function treats the random walk as continuous
        assert(max(abs(actual./expected-1)) < 0.005);

        % With almost no random walk, the two agree to rounding error
        expected = fcn_INTERNAL_exactAVAR(psd,1e-9,listOfIntervals,weights,dt,noiseModel);
        actual   = fcn_AVAR_avarFIR(psd,1e-9,listOfIntervals,filterOrder,weights,dt,noiseModel);
        assert(max(abs(actual./expected-1)) < 1e-10);
    end
end

%% TEST case 20002: same answer as simulated data
rng(1);
numberOfSteps = 2^18;
weights = fir1(10,0.25);
whiteNoise = fcn_AVAR_generateWhiteNoise(psd,1/dt,numberOfSteps+10);
randomWalk = fcn_AVAR_generateRandomWalk(rwc,1/dt,numberOfSteps+10);
filtered   = filter(weights,1,whiteNoise+randomWalk-randomWalk(11));
estimated  = fcn_AVAR_favar([filtered(11:end); 0],2.^(0:6)');
calculated = fcn_AVAR_avarFIR(psd,rwc,2.^(0:6)',10,weights,dt,0);
assert(max(abs(estimated./calculated-1)) < 0.1);

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The filter order must be a positive integer
    fcn_AVAR_avarFIR(psd,rwc,[1;2],1.5,fir1(3,0.25),dt,0);
    %% The noise model must be 0, 1 or 2
    fcn_AVAR_avarFIR(psd,rwc,[1;2],3,fir1(3,0.25),dt,5);
end

%% Functions follow
function exactAVAR = fcn_INTERNAL_exactAVAR(psd,rwc,listOfIntervals,weights,dt,noiseModel)
% Exact AVAR of a filtered random walk plus white noise, from the weights
weightsOnWalk = weights;
if noiseModel==1
    weightsOnWalk(1) = weightsOnWalk(1)-1;    % error: output minus true walk
end
exactAVAR = zeros(size(listOfIntervals));
for ith_interval = 1:numel(listOfIntervals)
    m = listOfIntervals(ith_interval);
    differenceOfAverages = [ones(1,m) -ones(1,m)]/m;
    onWalkSteps = conv(differenceOfAverages,ones(1,2*m));
    onWalkSteps = onWalkSteps(1:2*m);
    exactAVAR(ith_interval) = ...
        0.5*(psd/dt)*sum(conv(weights,differenceOfAverages).^2) + ...
        0.5*(rwc^2*dt)*sum(conv(weightsOnWalk,onWalkSteps).^2);
end
end % Ends fcn_INTERNAL_exactAVAR

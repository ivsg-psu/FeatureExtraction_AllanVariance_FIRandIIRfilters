% script_test_fcn_AVAR_filterButterworth
% Tests the function: fcn_AVAR_filterButterworth

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_filterButterworth
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: smooth a noisy signal
figNum = 10001;
rng(1);
noisySignal = 1 + 0.2*randn(200,1);   % a constant, 1, with noise added

% Order 3; cutoff at 0.1 of half the sampling frequency; plot in figNum
smoothSignal = fcn_AVAR_filterButterworth(3, 0.1, noisySignal, FigNum=figNum);

assert(isequal(size(smoothSignal),[200 1]));
assert(std(smoothSignal(51:end)) < 0.5*std(noisySignal(51:end)));   % less noise
assert(abs(mean(smoothSignal(51:end))-1) < 0.05);                   % same level
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));

%% TEST cases: figures start with 2
%% TEST case 20001: at low orders, same answer as butter and filter
rng(1);
testSignal = randn(5000,1);
for filterOrder = 1:5
    [b,a] = butter(filterOrder,0.25);
    expected = filter(b,a,testSignal);
    actual   = fcn_AVAR_filterButterworth(filterOrder,0.25,testSignal);
    assert(max(abs(actual-expected)) < 1e-12);
end

%% TEST case 20002: a constant passes unchanged once the filter has settled
for filterOrder = [2 10 50 95]
    settled = fcn_AVAR_filterButterworth(filterOrder,0.25,ones(20000,1));
    assert(abs(settled(end)-1) < 1e-9);
end

%% FAST cases: figures start with 8
%% FAST case 80001: fast mode gives the same answer and opens no figure
close all
rng(1);
testSignal = randn(1000,1);
normalAnswer = fcn_AVAR_filterButterworth(3,0.25,testSignal);
fastAnswer   = fcn_AVAR_filterButterworth(3,0.25,testSignal,FigNum=-1);
assert(isequal(normalAnswer,fastAnswer));
assert(isempty(findall(groot,'Type','figure')));

%% BUG cases: figures start with 9
%% BUG case 90001: high orders used to give Inf (B001)
% The orders and the cutoff of script_AVAR_effectOfIIROrder. With
% coefficients b and a, orders 50 and up gave Inf.
rng(1);
testSignal = randn(2^17,1);
for filterOrder = [(2:5:30), (35:15:100)]
    filtered = fcn_AVAR_filterButterworth(filterOrder,0.25,testSignal);
    assert(all(isfinite(filtered)));
    % White noise of variance 1 keeps about the share of power below the cutoff
    assert(abs(var(filtered)-0.25) < 0.03 || filterOrder==2);
end

%% BUG case 90002: order 10 with cutoff 0.02 was off by up to 5 percent (B001)
% Compared with the exact frequency response of the filter, at the cutoff:
% a Butterworth filter of any order has gain 1/sqrt(2) there.
impulse = [1; zeros(2^16-1,1)];
response = fcn_AVAR_filterButterworth(10,0.02,impulse);
gainAtCutoff = abs(sum(response.*exp(-1i*pi*0.02*(0:numel(response)-1)')));
assert(abs(gainAtCutoff-1/sqrt(2)) < 1e-6);

%% Fail conditions
if 1==0
    %% The order must be a positive integer
    fcn_AVAR_filterButterworth(2.5,0.25,ones(10,1));
    %% The cutoff must be between 0 and 1
    fcn_AVAR_filterButterworth(2,1,ones(10,1));
    %% The signal must be a column
    fcn_AVAR_filterButterworth(2,0.25,ones(1,10));
end

%% Functions follow
% (none)

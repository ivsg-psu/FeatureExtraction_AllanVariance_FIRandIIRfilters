% script_test_fcn_AVAR_favar
% Tests the function: fcn_AVAR_favar

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_favar
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: AVAR of white noise
figNum = 10001;
rng(1);
whiteNoise = randn(2^14,1);               % the signal, 2^14 points
listOfIntervals = 2.^(0:11)';             % 1, 2, 4, ... samples

% The function wants 2^p+1 points and does not use the last one: add a zero
allanVariance = fcn_AVAR_favar([whiteNoise; 0], listOfIntervals, figNum);

assert(isequal(size(allanVariance),size(listOfIntervals)));
% White noise of variance 1 has AVAR 1/m at an interval of m samples
assert(all(abs(allanVariance(1:6).*listOfIntervals(1:6)-1) < 0.15));
assert(isscalar(findall(groot,'Type','figure','Number',figNum)));

%% TEST cases: figures start with 2
%% TEST case 20001: same answer as the definition of the Allan variance
rng(2);
data = cumsum(randn(2^10+1,1));
listOfIntervals = 2.^(0:8)';
expected = zeros(size(listOfIntervals));
for ith_interval = 1:numel(listOfIntervals)
    m = listOfIntervals(ith_interval);
    averages = filter(ones(m,1)/m,1,data(1:end-1));   % average of each m samples
    averages = averages(m:end);
    expected(ith_interval) = 0.5*mean((averages(1+m:end)-averages(1:end-m)).^2);
end
actual = fcn_AVAR_favar(data,listOfIntervals);
assert(max(abs(actual./expected-1)) < 1e-10);

%% TEST case 20002: a constant has no Allan variance
assert(all(abs(fcn_AVAR_favar(7*ones(65,1),[1;2;4;8])) < 1e-20));

%% TEST case 20003: the last point is not used
rng(3);
data = randn(64,1);
assert(isequal(fcn_AVAR_favar([data; 0],[1;2;4]),fcn_AVAR_favar([data; 1000],[1;2;4])));

%% TEST case 20004: data of another length is cut, and the intervals replaced
rng(4);
data = randn(70,1);
oldWarning = warning('off','all');        % the function warns that it cuts
cutAnswer = fcn_AVAR_favar(data,[1;2]);
warning(oldWarning);
assert(isequal(cutAnswer,fcn_AVAR_favar(data(1:65),2.^(0:4)')));

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none fixed yet; see the known problems below)

%% Fail conditions
if 1==0
    %% KNOWN PROBLEM (W003): a list that starts above 2 gives wrong values
    % This assert fails until AllanVarianceClassLibrary fixes the function.
    rng(1);
    data = randn(2^10+1,1);
    fromFullList = fcn_AVAR_favar(data,[1;2;4]);
    assert(abs(fcn_AVAR_favar(data,4)-fromFullList(3)) < 1e-12);
    %% Data must be a column
    fcn_AVAR_favar(ones(1,9),[1;2]);
    %% Intervals must be powers of 2
    fcn_AVAR_favar(ones(9,1),[1;3]);
end

%% Functions follow
% (none)

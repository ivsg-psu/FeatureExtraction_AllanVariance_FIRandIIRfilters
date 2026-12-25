%% script_demo_FIRandIIRfilters_matchingFilter
% Demo: find the FIR filter that acts like a given IIR filter. The IIR
% filter's impulse response is cut off after p steps; the Allan variance of
% the error tells how large p must be.
%
% DRAFT: not yet seen by Sean Brennan.
%
% How to run: first run script_demo_FIRandIIRfilters from the repo root (it
% puts this repo's folders on the path), then either choose this demo from
% its menu, or type:
%       script_demo_FIRandIIRfilters_matchingFilter
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 5; script_demo_FIRandIIRfilters_matchingFilter
%
% It shows its work as panels in one figure, played by
% fcn_FIRandIIRfilters_demoPanels. It ends when the reader presses Close
% (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.1 (2026-12-22)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - First write of the script

% TO-DO:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Sean reviews this draft


%% Settings for this demo
secondsPerStep = 3;             % how long each step shows while playing
powerSpectralDensity  = 0.0004; % white noise [unit^2 s]
randomWalkCoefficient = 0.02;   % the true signal, a random walk [unit/sqrt(s)]
samplingFrequency     = 50;     % [Hz]
iirFilterOrder        = 3;      % the IIR (Butterworth) filter to match
iirCutoff             = 0.25;   % its normalized cutoff, fc/(fs/2)
largestFIROrder       = 40;     % FIR orders 1 to this are tried
allowedChange         = 0.01;   % the curve has settled when it changes less than this
ordersShown           = [3 7 11];

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_AVAR_avarFIR','file') || ~exist('fcn_FIRandIIRfilters_demoPanels','file')
	error('Run script_demo_FIRandIIRfilters first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: find the FIR filter that acts like an IIR filter', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
samplingInterval = 1/samplingFrequency;
listOfIntervals  = 2.^(0:16)';

% The IIR filter's impulse response: its answer to a single 1. The first
% p+1 values are the weights of the FIR filter of order p.
impulse         = [1; zeros(largestFIROrder,1)];
impulseResponse = fcn_AVAR_filterButterworth(iirFilterOrder, iirCutoff, impulse);

% The Allan variance of the error, for every FIR order
listOfOrders  = (1:largestFIROrder)';
allanVariance = zeros(numel(listOfIntervals),largestFIROrder);
for ith_order = 1:largestFIROrder
	filterWeights = impulseResponse(1:ith_order+1)';
	allanVariance(:,ith_order) = fcn_AVAR_avarFIR(powerSpectralDensity, randomWalkCoefficient, ...
		listOfIntervals, ith_order, filterWeights, samplingInterval, 1);
end

% How much the curve changes when one more weight is added
relativeChange = sqrt(sum((allanVariance(:,2:end)./allanVariance(:,1:end-1)-1).^2,1))';
matchingOrder  = find([0; diff(relativeChange<allowedChange)],1,'last');

% Both filters on the same noisy signal. The seed is fixed, so every run
% shows the same signal; the user's own random numbers are put back.
numberOfTimeSteps = 2^12;
randomState = rng;
rng(5);
noisySignal = fcn_AVAR_generateWhiteNoise(powerSpectralDensity, samplingFrequency, numberOfTimeSteps) + ...
	fcn_AVAR_generateRandomWalk(randomWalkCoefficient, samplingFrequency, numberOfTimeSteps);
rng(randomState);
outputIIR = fcn_AVAR_filterButterworth(iirFilterOrder, iirCutoff, noisySignal);
outputFIR = filter(impulseResponse(1:matchingOrder+1), 1, noisySignal);
largestDifference = max(abs(outputFIR-outputIIR));

% What the drawing function needs, in one structure
showSteps = 1001:1200;                          % 4 s of signal
sceneData.ImpulseResponse = impulseResponse;
sceneData.OrdersShown     = [ordersShown matchingOrder];
sceneData.ListOfTimes     = listOfIntervals*samplingInterval;
sceneData.Curves          = allanVariance(:,sceneData.OrdersShown);
sceneData.LongestCurve    = allanVariance(:,end);
sceneData.ListOfOrders    = listOfOrders(1:end-1);
sceneData.RelativeChange  = relativeChange;
sceneData.AllowedChange   = allowedChange;
sceneData.MatchingOrder   = matchingOrder;
sceneData.TimeValues      = (showSteps'-1)*samplingInterval;
sceneData.NoisySignal     = noisySignal(showSteps);
sceneData.OutputIIR       = outputIIR(showSteps);
sceneData.OutputFIR       = outputFIR(showSteps);

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene of that panel from
% scratch, so any panel can be shown again. Panel 4 has one step per FIR
% order shown.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): an IIR filter uses its own past output; an FIR filter only the last p inputs.'; ...
	'How large must p be for the two to act alike?'}, 1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2 (setup): the answer of the IIR filter (order %.0f, cutoff %.2f) to a single 1', iirFilterOrder, iirCutoff)}, 1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: cut off after p steps, these values are the weights of an FIR filter (here p = %.0f)', ordersShown(2))}, 1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'Panel 4: the Allan variance of the FIR filter''s error comes closer to the IIR filter''s as p grows'}, numel(sceneData.OrdersShown), secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: from p = %.0f on, one more weight changes the curve by less than %.2f', matchingOrder, allowedChange)}, 1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6 (summary): the FIR filter of order %.0f gives the same output, within %.1g unit.', matchingOrder, largestDifference); ...
	'Notice: a lower cutoff rings for longer, so it needs a much longer FIR filter.'; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, 1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_FIRandIIRfilters_demoPanels(panels, Goal=goalText, FigureTag='script_demo_FIRandIIRfilters_matchingFilter', StartPanel=startPanel);


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_FIRandIIRfilters_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one stage into cleared axes: 1 an empty plot, 2 the impulse
% response, 3 its first weights, 4 Allan variance curves (one more at each
% step), 5 the change from one order to the next, 6 both outputs over time
stepLines = {};
hold(demoAxes,'on');
grid(demoAxes,'on');

if stage <= 3
	steps = (0:numel(sceneData.ImpulseResponse)-1)';
	xlim(demoAxes,[-1 steps(end)]);
	ylim(demoAxes,[-0.1 0.4]);
	xlabel(demoAxes,'time step');
	ylabel(demoAxes,'filter output');
	if stage >= 2
		stem(demoAxes, steps, sceneData.ImpulseResponse, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2, 'DisplayName', 'IIR filter''s response to a single 1');
	end
	if 3 == stage
		used = 1:sceneData.OrdersShown(2)+1;
		stem(demoAxes, steps(used), sceneData.ImpulseResponse(used), 'filled', 'Color', [0 0 0.9], 'LineWidth', 1.8, ...
			'DisplayName', sprintf('Weights of the FIR filter, p = %.0f', sceneData.OrdersShown(2)));
	end
	if stage >= 2
		legend(demoAxes);
	end

elseif 4 == stage
	set(demoAxes,'XScale','log','YScale','log');
	plot(demoAxes, sceneData.ListOfTimes, sceneData.LongestCurve, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 8, 'DisplayName', 'IIR filter');
	colors = [1 0.5 0; 0 0 1; 0 0.7 0.8; 0.9 0 0];
	for k = 1:stepIndex
		plot(demoAxes, sceneData.ListOfTimes, sceneData.Curves(:,k), '-', 'Color', colors(k,:), 'LineWidth', 1.8, ...
			'DisplayName', sprintf('FIR, p = %.0f', sceneData.OrdersShown(k)));
	end
	xlabel(demoAxes,'correlation time [s]');
	ylabel(demoAxes,'Allan variance of the error [unit^2]');
	xlim(demoAxes,sceneData.ListOfTimes([1 end])');
	ylim(demoAxes,[1e-7 1e-1]);
	legend(demoAxes);
	stepLines = {sprintf('Now p = %.0f', sceneData.OrdersShown(stepIndex))};

elseif 5 == stage
	set(demoAxes,'YScale','log');
	plot(demoAxes, sceneData.ListOfOrders, sceneData.RelativeChange, 'b.-', 'LineWidth', 1.5, 'MarkerSize', 12, 'DisplayName', 'Change of the curve with one more weight');
	plot(demoAxes, [0 numel(sceneData.ListOfOrders)+1], sceneData.AllowedChange*[1 1], 'k--', 'LineWidth', 1.2, 'DisplayName', 'Allowed change');
	plot(demoAxes, sceneData.MatchingOrder, sceneData.RelativeChange(sceneData.MatchingOrder), 'p', 'MarkerSize', 16, ...
		'MarkerFaceColor', [0.9 0 0], 'MarkerEdgeColor', 'k', 'DisplayName', sprintf('p = %.0f', sceneData.MatchingOrder));
	xlabel(demoAxes,'FIR filter order p');
	ylabel(demoAxes,'relative change');
	xlim(demoAxes,[0 numel(sceneData.ListOfOrders)+1]);
	legend(demoAxes);

else
	plot(demoAxes, sceneData.TimeValues, sceneData.NoisySignal, '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 9, 'DisplayName', 'Noisy signal');
	plot(demoAxes, sceneData.TimeValues, sceneData.OutputIIR, '-', 'Color', [0.55 0.75 1], 'LineWidth', 6, 'DisplayName', 'IIR filter');
	plot(demoAxes, sceneData.TimeValues, sceneData.OutputFIR, 'r-', 'LineWidth', 1.4, 'DisplayName', sprintf('FIR filter, p = %.0f', sceneData.MatchingOrder));
	xlabel(demoAxes,'time [s]');
	ylabel(demoAxes,'amplitude [unit]');
	xlim(demoAxes,sceneData.TimeValues([1 end])');
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene

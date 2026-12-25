%% script_demo_FIRandIIRfilters_iirFilterError
% Demo: which cutoff frequency should an IIR filter have? A noisy signal is
% filtered with a high, a low and the best cutoff. The Allan variance of
% the error shows which is which, and agrees with the mean squared error.
%
% DRAFT: not yet seen by Sean Brennan.
%
% How to run: first run script_demo_FIRandIIRfilters from the repo root (it
% puts this repo's folders on the path), then either choose this demo from
% its menu, or type:
%       script_demo_FIRandIIRfilters_iirFilterError
% To open it at a chosen panel, set demoStartPanel first:
%       demoStartPanel = 6; script_demo_FIRandIIRfilters_iirFilterError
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
secondsPerStep = 3;             % how long each panel shows while playing
powerSpectralDensity  = 0.0004; % white noise [unit^2 s]
randomWalkCoefficient = 0.02;   % the true signal, a random walk [unit/sqrt(s)]
samplingFrequency     = 50;     % [Hz]
numberOfTimeSteps     = 2^17;   % about 44 minutes of signal
filterOrder           = 3;      % order of every filter
listOfCutoffs = [0.001 0.002 0.003 0.005 0.007 0.01 0.015 0.02 0.03 0.05 0.1 0.2 0.4 0.8]';
cutoffTooHigh = 0.4;
cutoffTooLow  = 0.002;

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_AVAR_filterButterworth','file') || ~exist('fcn_FIRandIIRfilters_demoPanels','file')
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
goalText = sprintf('%s: find the best cutoff of an IIR filter', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
samplingInterval = 1/samplingFrequency;
listOfIntervals  = 2.^(0:14)';
startSteps       = 2^14;        % the filters settle before the part that is used

% The true signal and the noisy one. The seed is fixed, so every run shows
% the same signal; the user's own random numbers are put back afterward.
randomState = rng;
rng(5);
whiteNoise = fcn_AVAR_generateWhiteNoise(powerSpectralDensity, samplingFrequency, numberOfTimeSteps+startSteps);
trueSignal = fcn_AVAR_generateRandomWalk(randomWalkCoefficient, samplingFrequency, numberOfTimeSteps+startSteps);
rng(randomState);
trueSignal  = trueSignal - trueSignal(startSteps+1);
noisySignal = trueSignal + whiteNoise;
keep = startSteps+1:startSteps+numberOfTimeSteps;

% For each filter: the error, its mean square, and its Allan variance
meanSquaredError = zeros(size(listOfCutoffs));
allanVariance    = zeros(numel(listOfIntervals),numel(listOfCutoffs));
filteredSignals  = zeros(numberOfTimeSteps,numel(listOfCutoffs));
for ith_cutoff = 1:numel(listOfCutoffs)
	filteredSignal = fcn_AVAR_filterButterworth(filterOrder, listOfCutoffs(ith_cutoff), noisySignal);
	filteredSignals(:,ith_cutoff) = filteredSignal(keep);
	filterError = trueSignal(keep)-filteredSignal(keep);
	meanSquaredError(ith_cutoff) = mean(filterError.^2);
	allanVariance(:,ith_cutoff)  = fcn_AVAR_favar([filterError; 0], listOfIntervals);
end
areaOfAVAR = 0.5*sum(allanVariance(1:end-1,:)+allanVariance(2:end,:),1)';
[~,indexBest]    = min(areaOfAVAR);
[~,indexBestMSE] = min(meanSquaredError);
cutoffBest = listOfCutoffs(indexBest);

% What the drawing function needs, in one structure
showSteps = 1:40*samplingFrequency;             % 40 s in which the signal falls
sceneData.TimeValues   = (showSteps'-1)*samplingInterval;
sceneData.TrueSignal   = trueSignal(keep(showSteps));
sceneData.NoisySignal  = noisySignal(keep(showSteps));
sceneData.CutoffsShown = [cutoffTooHigh; cutoffBest; cutoffTooLow];
[~,indexShown] = ismember(sceneData.CutoffsShown, listOfCutoffs);
sceneData.Filtered     = filteredSignals(showSteps,indexShown);
sceneData.Curves       = allanVariance(:,indexShown);
sceneData.ListOfTimes  = listOfIntervals*samplingInterval;
sceneData.ListOfCutoffs = listOfCutoffs;
sceneData.AreaOfAVAR   = areaOfAVAR;
sceneData.MSE          = meanSquaredError;
sceneData.IndexBest    = indexBest;
sceneData.IndexBestMSE = indexBestMSE;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene of that panel from
% scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage);
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf('Panel 1 (goal): a Butterworth filter of order %.0f keeps what lies below its cutoff frequency. Which cutoff is best?', filterOrder)}, 1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2 (setup): the true signal wanders at random; the measurement adds white noise'}, 1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: cutoff %.3g is too high: much of the noise passes', cutoffTooHigh)}, 1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: cutoff %.3g is too low: the output is late and misses the changes', cutoffTooLow)}, 1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 5: cutoff %.3g follows the signal, with little noise', cutoffBest)}, 1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({'Panel 6: the Allan variance of the error shows both faults:'; ...
	'noise is high on the left, at short times; a late output is high in the middle, at longer times'}, 1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({'Panel 7: the area under that curve, for every cutoff: small means a good filter'}, 1, secondsPerStep, drawStage(7)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 8 (summary): the area is lowest at cutoff %.3g; the mean squared error at cutoff %.3g.', cutoffBest, listOfCutoffs(indexBestMSE)); ...
	'Notice: cutoffs are given as a share of half the sampling frequency (0.02 is 0.5 Hz here).'; ...
	['Press the ' char(215) ' button (or q) to end the demo; the arrow keys step back and forward through it.']}, 1, secondsPerStep, drawStage(8))];

%% Play the panels
fcn_FIRandIIRfilters_demoPanels(panels, Goal=goalText, FigureTag='script_demo_FIRandIIRfilters_iirFilterError', StartPanel=startPanel);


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
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage)
% Draws one stage into cleared axes: 1 to 5 the signals over time, 6 the
% Allan variance of the error, 7 its area over the cutoff, 8 the area and
% the mean squared error together
stepLines = {};
colors = [0.85 0.33 0.10; 0 0 0.9; 0.8 0 0.8];   % too high, best, too low
names  = {'too high','best','too low'};
hold(demoAxes,'on');
grid(demoAxes,'on');

if stage <= 5
	xlim(demoAxes,[0 40]);
	middle = mean(sceneData.TrueSignal);
	ylim(demoAxes,middle+[-0.4 0.4]);
	xlabel(demoAxes,'time [s]');
	ylabel(demoAxes,'amplitude [unit]');
	if stage >= 2
		plot(demoAxes, sceneData.TimeValues, sceneData.NoisySignal, '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 4, 'DisplayName', 'Measured: true + noise');
	end
	if stage >= 2 && stage ~= 3
		plot(demoAxes, sceneData.TimeValues, sceneData.TrueSignal, 'k-', 'LineWidth', 2.5, 'DisplayName', 'True signal');
	end
	if stage >= 3
		shown = [1 3 2];                         % panels 3, 4, 5
		k = shown(stage-2);
		plot(demoAxes, sceneData.TimeValues, sceneData.Filtered(:,k), '-', 'Color', colors(k,:), 'LineWidth', 1.2, ...
			'DisplayName', sprintf('Filtered, cutoff %.3g', sceneData.CutoffsShown(k)));
	end
	if 3 == stage
		plot(demoAxes, sceneData.TimeValues, sceneData.TrueSignal, 'k-', 'LineWidth', 2.5, 'DisplayName', 'True signal');
	end
	if stage >= 2
		legend(demoAxes);
	end

elseif 6 == stage
	set(demoAxes,'XScale','log','YScale','log');
	for k = 1:3
		plot(demoAxes, sceneData.ListOfTimes, sceneData.Curves(:,k), '-', 'Color', colors(k,:), 'LineWidth', 2, ...
			'DisplayName', sprintf('Cutoff %.3g (%s)', sceneData.CutoffsShown(k), names{k}));
	end
	xlabel(demoAxes,'correlation time [s]');
	ylabel(demoAxes,'Allan variance of the error [unit^2]');
	axis(demoAxes,'tight');
	legend(demoAxes);

else
	set(demoAxes,'XScale','log','YScale','log');
	plot(demoAxes, sceneData.ListOfCutoffs, sceneData.AreaOfAVAR, 'k-', 'LineWidth', 2, 'DisplayName', 'Area under the Allan variance');
	plot(demoAxes, sceneData.ListOfCutoffs(sceneData.IndexBest), sceneData.AreaOfAVAR(sceneData.IndexBest), 'p', ...
		'MarkerSize', 16, 'MarkerFaceColor', colors(2,:), 'MarkerEdgeColor', 'k', 'DisplayName', 'Lowest area');
	if 8 == stage
		plot(demoAxes, sceneData.ListOfCutoffs, sceneData.MSE, '--', 'Color', [0 0.55 0.2], 'LineWidth', 2, 'DisplayName', 'Mean squared error');
		plot(demoAxes, sceneData.ListOfCutoffs(sceneData.IndexBestMSE), sceneData.MSE(sceneData.IndexBestMSE), 'o', ...
			'MarkerSize', 9, 'MarkerFaceColor', [0 0.55 0.2], 'MarkerEdgeColor', 'k', 'DisplayName', 'Lowest error');
	end
	xlabel(demoAxes,'normalized cutoff frequency');
	ylabel(demoAxes,'[unit^2]');
	xlim(demoAxes,[0.001 0.8]);
	ylim(demoAxes,[4e-4 4e-2]);
	legend(demoAxes);
end
end % Ends fcn_INTERNAL_drawScene

function outputSignal = fcn_AVAR_filterButterworth(filterOrder, cutoffFrequency, inputSignal, options)
%% fcn_AVAR_filterButterworth
%   Filters a signal with a low-pass Butterworth (IIR) filter, in a way that
%   stays accurate at high filter orders.
%
%   Why not simply [b,a] = butter(n,w); y = filter(b,a,x)? The coefficients
%   b and a of a high-order filter need more digits than a computer number
%   holds. The rounded filter then differs from the wanted one, and can even
%   be unstable: with a cutoff of 0.25, the output grows to Inf from about
%   order 50. Here the filter is split into a chain of second-order filters
%   ("second-order sections"), which does not have this problem.
%
% FORMAT:
%
%   outputSignal = fcn_AVAR_filterButterworth(filterOrder, cutoffFrequency, inputSignal, (FigNum=figNum))
%
% INPUTS:
%
%   filterOrder: order of the filter, a positive integer.
%   cutoffFrequency: normalized cutoff frequency fc/(fs/2), between 0 and 1.
%   inputSignal: N x 1 vector, the signal to filter.
%
%   (optional, as Name=Value)
%   FigNum: figure number for a plot of input and output. [] (default): no
%   plot. -1: fast mode, no input checks and no plot.
%
% OUTPUTS:
%
%   outputSignal: N x 1 vector, the filtered signal. The filter starts at
%   rest, as MATLAB's "filter" does.
%
% DEPENDENCIES:
%
%   Signal Processing Toolbox (butter, zp2sos, sosfilt)
%
% EXAMPLES:
%
%   See the script: script_test_fcn_AVAR_filterButterworth.m
%   for a full test suite.
%
% This function was written on 2026_12_24 by Sean Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_AVAR_filterButterworth
%   % * Wrote the function, to replace butter and filter with coefficients
%   %   b and a, which were unstable at orders 50 and up
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_AVAR_filterButterworth
%   % * The two debug flags carry this repo's name (IVSG template)

% TO-DO:
%
% - (none)

arguments
    filterOrder
    cutoffFrequency
    inputSignal
    options.FigNum = []
end
figNum = options.FigNum;

%% Debugging and Input checks
flag_max_speed = isequal(figNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if flag_max_speed
    flag_check_inputs = 0;
else
    if strcmp(getenv('MATLABFLAG_FIRANDIIRFILTERS_FLAG_CHECK_INPUTS'),'0')
        flag_check_inputs = 0;
    end
    if strcmp(getenv('MATLABFLAG_FIRANDIIRFILTERS_FLAG_DO_DEBUG'),'1')
        flag_do_debug = 1;
    end
end

if flag_do_debug
    st = dbstack;
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% Check input arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_check_inputs
    if ~isnumeric(filterOrder) || ~isreal(filterOrder) || ~isscalar(filterOrder) || ...
            ~(filterOrder>=1) || ~isfinite(filterOrder) || floor(filterOrder)~=filterOrder
        error('fcn_AVAR_filterButterworth:badOrder', ...
            'The filterOrder input must be a positive integer.');
    end
    if ~isnumeric(cutoffFrequency) || ~isreal(cutoffFrequency) || ~isscalar(cutoffFrequency) || ...
            ~(cutoffFrequency>0 && cutoffFrequency<1)
        error('fcn_AVAR_filterButterworth:badCutoff', ...
            'The cutoffFrequency input must be a number between 0 and 1 (not 0 or 1 itself).');
    end
    if ~isnumeric(inputSignal) || ~isreal(inputSignal) || ~iscolumn(inputSignal) || isempty(inputSignal)
        error('fcn_AVAR_filterButterworth:badSignal', ...
            'The inputSignal input must be an N x 1 vector of real numbers.');
    end
end

flag_do_plots = ~isempty(figNum) && ~flag_max_speed;

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Ask for zeros, poles and gain: these stay accurate at high orders
[filterZeros,filterPoles,filterGain] = butter(filterOrder,cutoffFrequency);

% Group them into second-order filters, and run the signal through the chain
[secondOrderSections,overallGain] = zp2sos(filterZeros,filterPoles,filterGain);
outputSignal = overallGain*sosfilt(secondOrderSections,inputSignal);

%% Any debugging?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots
    fh = figure(figNum);
    clf(fh);
    ah = axes(fh);
    hold(ah,'on');
    grid(ah,'on');
    plot(ah,inputSignal,'k.','DisplayName','Input');
    plot(ah,outputSignal,'m-','LineWidth',1.2,'DisplayName','Output');
    legend(ah,'Location','best');
    xlabel(ah,'Time step [number of samples]');
    ylabel(ah,'Amplitude [unit]');
    title(ah,sprintf('Butterworth filter, order %d, cutoff %g',filterOrder,cutoffFrequency));
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends fcn_AVAR_filterButterworth

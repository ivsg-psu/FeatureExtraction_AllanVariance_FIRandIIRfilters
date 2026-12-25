% script_test_fcn_AVAR_checkInputsToFunctions
% Tests the function: fcn_AVAR_checkInputsToFunctions

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_AVAR_checkInputsToFunctions
%   % * Wrote the script

%% Set up the workspace
close all

%% DEMO cases: figures start with 1
%% DEMO case 10001: a good value passes without a word
samplingInterval = 0.02;
fcn_AVAR_checkInputsToFunctions(samplingInterval, 'positive');

%% DEMO case 10002: a bad value stops with an error that names the variable
samplingInterval = -0.02;
errorText = '';
try
    fcn_AVAR_checkInputsToFunctions(samplingInterval, 'positive');
catch ME
    errorText = ME.message;
end
assert(strcmp(errorText,'The samplingInterval input must be a positive number'));

%% TEST cases: figures start with 2
%% TEST case 20001: each type accepts good values and refuses bad ones
% One row per check: type, value, whether it should pass
checks = {
    'string',                'abc',            true
    'string',                5,                false
    'number',                -2.5,             true
    'number',                [1 2],            false
    'non negative',          0,                true
    'non negative',          -1,               false
    'non negative integer',  0,                true
    'non negative integer',  1.5,              false
    'positive',              0.1,              true
    'positive',              0,                false
    'positive integer',      3,                true
    'positive integer',      3.5,              false
    'avar',                  [0;1],            true
    'avar',                  [0 1],            false
    'correlation time',      [0.1;0.2],        true
    'correlation time',      [0;1],            false
    'avar data',             [1;-2],           true
    'avar data',             [1 -2],           false
    'mavar data',            [1 2;3 4],        true
    'mavar data',            'abc',            false
    'avar interval',         [1;3;7],          true
    'avar interval',         [3;1],            false
    'favar data',            ones(9,1),        true
    'favar data',            ones(8,1),        false
    'favar dataT',           ones(8,1),        true
    'favar dataT',           ones(2,1),        false
    'mfavar data',           ones(9,2),        true
    'mfavar data',           ones(8,2),        false
    'favar weights',         ones(9,1),        true
    'favar weights',         -ones(9,1),       false
    'favar weightsT',        ones(8,1),        true
    'favar weightsT',        ones(4,1),        false
    'favar interval',        [1;2;4],          true
    'favar interval',        [1;3],            false
    'dfavar data',           ones(10,1),       true
    'dfavar data',           ones(9,1),        false
    'dfavar weights',        ones(10,1),       true
    'dfavar weights',        ones(9,1),        false
    'time vector',           [0;0;1],          true
    'time vector',           [1;0],            false
    'probability',           0.95,             true
    'probability',           95,               false
    'quantization constant', 1.5,              true
    'quantization constant', 3,                false
    };
for ith_check = 1:size(checks,1)
    value = checks{ith_check,2};
    passed = true;
    try
        fcn_AVAR_checkInputsToFunctions(value,checks{ith_check,1});
    catch
        passed = false;
    end
    if passed~=checks{ith_check,3}
        error('Row %d, type "%s": passed is %d.',ith_check,checks{ith_check,1},passed);
    end
end

%% TEST case 20002: the type name may be in capitals
value = 1;
fcn_AVAR_checkInputsToFunctions(value,'POSITIVE');

%% FAST cases: figures start with 8
% (none: this function has no fast mode)

%% BUG cases: figures start with 9
% (none)

%% Fail conditions
if 1==0
    %% The type must be given as text
    fcn_AVAR_checkInputsToFunctions(1,2);
end

%% Functions follow
% (none)

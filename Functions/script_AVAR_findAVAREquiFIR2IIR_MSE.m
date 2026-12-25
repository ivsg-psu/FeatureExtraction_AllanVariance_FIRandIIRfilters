%%%%%%%%%%%%%%%%%% script_AVAR_findAVAREquiFIR2IIR_MSE.m %%%%%%%%%%%%%%%%%%
%% Purpose:
%   The purpose of this script is to compare FIR approximations of an IIR
%   filter with the IIR filter itself, using the mean squared difference of
%   their outputs.
%
% Author:  Satya Prasad
% Created: 2023/12/06

% REVISION HISTORY:
%
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_AVAR_findAVAREquiFIR2IIR_MSE
%   % * The header names this file and says what it does

%% Prepare the workspace
clear all %#ok<CLALL>
close all
clc

%% Initialization
rng('default')

%% Define inputs and other parameters
list_of_FIR_filter_orders = (1:100);

sampling_frequency   = 50; % [Hz]
sampling_interval    = 1/sampling_frequency; % [second]
number_of_time_steps = 2^19;

p = floor(log2(number_of_time_steps));
list_of_correlation_intervals = 2.^(0:p-3)'; % List of correlation intervals

% Noise parameters
power_spectral_density  = 0.0004; % [unit^2 s]
random_walk_coefficient = 0.02; % [unit/sqrt(s)]

% IIR filter parameters
iir_filter_order = 3; %'n' in the function 'butter'
iir_cutoff_freq  = 0.25; %'Wn = fc/(fs/2)' in the function 'butter'

%% Synthesize input signal
white_noise  = fcn_AVAR_generateWhiteNoise(power_spectral_density,...
               sampling_frequency,number_of_time_steps+iir_filter_order); % White noise
random_walk  = fcn_AVAR_generateRandomWalk(random_walk_coefficient,...
               sampling_frequency,number_of_time_steps+iir_filter_order); % Random walk
random_walk  = random_walk - random_walk(iir_filter_order+1);
input_signal = random_walk + white_noise; % Test signal
time_vector  = (0:number_of_time_steps-1)/sampling_frequency;

%% IIR (butterworth) filter coefficients
[A,B,C,D]     = butter(iir_filter_order,iir_cutoff_freq);
[b_num,a_den] = butter(iir_filter_order,iir_cutoff_freq);
iir_response  = filter(b_num,a_den,input_signal);
iir_response  = iir_response(iir_filter_order+1:end);

%% Compare AVAR of FIR approximation of IIR filter (Varying Order)
number_of_FIR_filters = numel(list_of_FIR_filter_orders);
mse_AVAR              = NaN(1,number_of_FIR_filters);
for index_fir = 1:number_of_FIR_filters
    % Calculate FIR filter weights using state matrices and filter order
    filter_order      = list_of_FIR_filter_orders(index_fir);
    filter_weights    = NaN(filter_order+1,1);
    filter_weights(1) = D;
    for i = 2:filter_order+1
        filter_weights(i) = C*(A^(i-2))*B;
    end % NOTE: END FOR loop 'filter_order+1'
    
    fir_response = filter(filter_weights,1,input_signal);
    fir_response = fir_response(iir_filter_order+1:end);
    if 23==filter_order
        fir_response_des = fir_response;
    end
    % Calculated Allan Variance
    mse_AVAR(1,index_fir) = mean((fir_response-iir_response).^2);
end % NOTE: END FOR loop 'number_of_FIR_filters'

%% Demonstrate relative distance between AVAR curves
figure(01)
clf
width = 540; height = 400; right = 100; bottom = 100;
set(gcf, 'position', [right, bottom, width, height])
hold on
grid on
plot(list_of_FIR_filter_orders,mse_AVAR,'b','Linewidth',1.2)
set(gca,'YScale','log','FontSize',13)
ylabel('Mean Squared Error $[Unit^2]$','Interpreter','latex','FontSize',18)
xlabel('FIR Filter Order','Interpreter','latex','FontSize',18)
title(['$M =$ ' num2str(iir_filter_order) ', $\omega_{n} =$ ' num2str(iir_cutoff_freq)],...
      'Interpreter','latex','FontSize',18)
xlim([0 50])

figure(02)
clf
width = 540; height = 400; right = 100; bottom = 100;
set(gcf, 'position', [right, bottom, width, height])
hold on
grid on
plot(time_vector,iir_response,'r','Linewidth',1.2)
plot(time_vector,fir_response_des,'b--','Linewidth',1.2)
legend('IIR','AVAR-equivalent FIR','Interpreter','latex','FontSize',13,'Location','best')
set(gca,'FontSize',13)
ylabel('Amplitude $[Unit]$','Interpreter','latex','FontSize',18)
xlabel('Time [s]','Interpreter','latex','FontSize',18)
xlim([50 75])
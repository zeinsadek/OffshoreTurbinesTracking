%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OFFSHORE TURBINES: AVERAGE MOTION POWER SPECTRA
% STANDALONE: LOAD TRACKING, COMPUTE PSD, AVERAGE, AND PLOT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% One mean spectrum per arrangement, wavelength, steepness, and DOF.
% Equal weight per available turbine/spacing spectrum, using linear PSD.
% Requires the tracking MAT-file and Signal Processing Toolbox.
% No other scripts, saved spectra, custom functions, or colormaps are needed.
% No-wave cases are excluded. No additional noisy-tracking screen is applied.

clear; close all; clc;

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% IMPORT TRACKING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Paths and tracking filter version
offshore_path = "/Users/zeinsadek/Desktop/Experiments/Offshore";
tracking_path = fullfile(offshore_path, "Tracking/Data/Matfiles");
harmonic_cutoff = 5;

tracking_file = sprintf( ...
    'OffshoreTracking_AllDataCombined_SavitskyGolay_Cutoff_%1.0f.mat', ...
    harmonic_cutoff);
tracking_file = fullfile(tracking_path, 'AllData', tracking_file);

assert(isfile(tracking_file), 'Tracking file not found: %s', tracking_file);
assert(exist('pwelch', 'file') ~= 0, ...
    'This script requires Signal Processing Toolbox.');

fprintf('Loading tracking data...\n\n')
loaded = load(tracking_file, 'tracking');
full_tracking = loaded.tracking;
clear loaded

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS AND NAMING CONVENTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

farm_arrangements = {'Inline', 'Staggered'};
farm_spacings = [5, 4.5, 4, 3.5, 3];
wavelengths = [2,3,4,5];
wave_steepnesses = [0.06, 0.09, 0.12];

% Change to 'turbines' to average across every turbine in each arrangement.
turbine_selection = 'centers';
turbine_catalog.Inline.centers = [2,5,8,10];
turbine_catalog.Staggered.centers = [2,4,7,9];
turbine_catalog.Inline.turbines = 1:12;
turbine_catalog.Staggered.turbines = 1:10;

% To include the SX50-only cases, add 25 and 33 to wavelengths above.
wavelengths_from_string = struct('LM2', 2, 'LM25', 2.5, ...
    'LM3', 3, 'LM33', 5/1.5, 'LM4', 4, 'LM5', 5);
forcing_frequencies = struct('LM2', 2.2813, 'LM25', 2.0402, ...
    'LM3', 1.8617, 'LM33', 1.7651, 'LM4', 1.6075, 'LM5', 1.4273);

DOFs = {'x_kal', 'y_kal', 'z_kal', 'roll_kal', 'pitch_kal', 'yaw_kal'};
DOF_names.x_kal = 'Surge';
DOF_names.y_kal = 'Heave';
DOF_names.z_kal = 'Sway';
DOF_names.roll_kal = 'Roll';
DOF_names.pitch_kal = 'Pitch';
DOF_names.yaw_kal = 'Yaw';
translations = {'x_kal', 'y_kal', 'z_kal'};

% Same Welch settings as the original script
sampling_frequency = 30;
% psd_options.n_periods = 36;
psd_options.n_periods = 24;
psd_options.overlap = 0.5;
psd_options.detrend = 'linear';

labelFontSize = 10;
tickFontSize = 8;
colors = lines(length(wavelengths));
steepness_styles = {'-', '--', ':'};

%%

Fs = 30;
f_wave = forcing_frequencies.LM5;

turbine = 7;

time = full_tracking.Inline.SX50.LM5_AK12(turbine).time;
signal1 = full_tracking.Inline.SX50.LM5_AK12(turbine).pitch_kal;
signal2 = full_tracking.Inline.SX50.LM5_AK12(turbine).yaw_kal;

x = detrend(signal1(:), 'constant');   % Remove mean
y = detrend(signal2(:), 'constant');

% Welch settings
windowLength = floor(length(x)/12);
window = hann(windowLength);
noverlap = floor(windowLength/2);     % 50% overlap
nfft = 2^nextpow2(windowLength);

% Magnitude-squared coherence
[Cxy, f] = mscohere(x, y, window, noverlap, nfft, Fs);

% Plot
figure('Color', 'white')
plot(f / f_wave, Cxy, 'LineWidth', 1.5)
xlabel('Frequency [Hz]')
ylabel('Magnitude-squared coherence')
ylim([0, 1])
xlim([0, Fs/2])
grid on

xticks(0:1:15)
% xline(1:10, 'linewidth', 2)
% xline(0.5:10.5, 'linewidth', 2, 'LineStyle', '--')
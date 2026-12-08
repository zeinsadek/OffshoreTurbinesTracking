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

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COMPUTE AND AVERAGE SPECTRA ACROSS TURBINES AND SPACINGS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

average_spectra = struct;
fprintf('Computing and averaging motion spectra...\n\n')

% Loop through farm arrangements
for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking, arrangement), continue; end
    turbines = turbine_catalog.(arrangement).(turbine_selection);

    % Loop through wavelengths and steepnesses
    for w = 1:length(wavelengths)
        wavelength_name = ['LM', num2str(wavelengths(w))];
        wave_frequency = forcing_frequencies.(wavelength_name);

        for st = 1:length(wave_steepnesses)
            steep = sprintf('%02d', round(100 * wave_steepnesses(st)));
            wave = [wavelength_name, '_AK', steep];

            % Loop through DOFs
            for d = 1:length(DOFs)
                DOF = DOFs{d};
                PSD_tmp = [];
                average_frequency = [];
                num_spectra = 0;
                num_spacings = 0;

                % Loop through farm spacings
                for s = 1:length(farm_spacings)
                    spacing = ['SX', num2str(round(farm_spacings(s) * 10))];
                    if ~isfield(full_tracking.(arrangement), spacing) || ...
                            ~isfield(full_tracking.(arrangement).(spacing), wave)
                        continue
                    end
                    case_data = full_tracking.(arrangement).(spacing).(wave);
                    num_before = num_spectra;

                    % Loop through turbine positions
                    for c = 1:length(turbines)
                        turbine = turbines(c);
                        if turbine > length(case_data) || ...
                                ~isfield(case_data(turbine), DOF)
                            continue
                        end
                        signal = case_data(turbine).(DOF);

                        % Compute each signal's PSD before averaging
                        psd_result = compute_welch_psd(signal, ...
                            sampling_frequency, wave_frequency, psd_options);
                        if isempty(psd_result), continue; end

                        frequency = psd_result.f_norm;
                        power_spectra = psd_result.Pxx;

                        % Use the first available spectrum's native grid
                        if isempty(average_frequency)
                            average_frequency = frequency;
                            PSD_tmp = nan(length(frequency), ...
                                length(farm_spacings) * length(turbines));
                        end

                        % Align grids only if needed; do not extrapolate
                        num_spectra = num_spectra + 1;
                        if isequal(frequency, average_frequency)
                            PSD_tmp(:,num_spectra) = power_spectra;
                        else
                            PSD_tmp(:,num_spectra) = interp1(frequency, ...
                                power_spectra, average_frequency, 'linear', nan);
                        end
                    end
                    if num_spectra > num_before
                        num_spacings = num_spacings + 1;
                    end
                end

                if num_spectra == 0, continue; end
                PSD_tmp = PSD_tmp(:,1:num_spectra);

                % Arithmetic mean of linear PSD, not dB or time signals
                result.f = average_frequency * wave_frequency;
                result.f_norm = average_frequency;
                result.Pxx = mean(PSD_tmp, 2, 'omitnan');
                result.n_spectra = num_spectra;
                result.n_spacings = num_spacings;
                result.n_per_frequency = sum(isfinite(PSD_tmp), 2);
                average_spectra.(arrangement).(wave).(DOF) = result;

                fprintf('%s: %s, %s -- %d spectra, %d spacings\n', ...
                    arrangement, wave, DOF_names.(DOF), num_spectra, num_spacings)
            end
        end
    end
end

assert(~isempty(fieldnames(average_spectra)), ...
    'No matching signals found. Check the tracking data and selected cases.');

clear full_tracking case_data signal PSD_tmp

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DIAGNOSTIC PLOTS: ONE FIGURE PER DOF
% COLORS = WAVELENGTH, LINE STYLES = WAVE STEEPNESS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for d = 1:length(DOFs)
    DOF = DOFs{d};
    name = DOF_names.(DOF);

    figure('color', 'white', 'units', 'centimeters', ...
        'position', [10,10,24,10], 'name', [name, ' - Average PSD'])
    tile = tiledlayout(1, length(farm_arrangements), ...
        'padding', 'tight', 'TileSpacing', 'compact');
    h = gobjects(1, length(farm_arrangements));
    sgtitle([name, ': mean spectra across turbine positions and spacings'], ...
        'fontsize', labelFontSize)

    for a = 1:length(farm_arrangements)
        arrangement = farm_arrangements{a};
        h(a) = nexttile(tile);
        hold on
        title(arrangement, 'fontsize', labelFontSize)

        for w = 1:length(wavelengths)
            wavelength_name = ['LM', num2str(wavelengths(w))];
            wavelength_value = wavelengths_from_string.(wavelength_name);

            for st = 1:length(wave_steepnesses)
                steep = sprintf('%02d', round(100 * wave_steepnesses(st)));
                wave = [wavelength_name, '_AK', steep];
                if ~isfield(average_spectra, arrangement) || ...
                        ~isfield(average_spectra.(arrangement), wave) || ...
                        ~isfield(average_spectra.(arrangement).(wave), DOF)
                    continue
                end
                result = average_spectra.(arrangement).(wave).(DOF);

                % Zero PSD cannot be displayed on a logarithmic axis.
                plot_power = result.Pxx;
                plot_power(plot_power <= 0) = nan;
                plot(result.f_norm, plot_power, 'color', colors(w,:), ...
                    'linestyle', steepness_styles{st}, 'linewidth', 1.2, ...
                    'DisplayName', sprintf('$\\lambda/D = %g$, $ak = %.2f$', ...
                    wavelength_value, wave_steepnesses(st)))
            end
        end

        xline(0.5:0.5:3, '--', 'color', [0.75,0.75,0.75], ...
            'HandleVisibility', 'off')
        set(gca, 'YScale', 'log', 'fontsize', tickFontSize, ...
            'TickLabelInterpreter', 'latex')
        xlim([0,3])
        box on
        if ~isempty(findobj(h(a), 'Type', 'line'))
            legend('interpreter', 'latex', 'box', 'off', ...
                'location', 'northeast', 'fontsize', tickFontSize)
        end
        hold off
    end

    xlabel(tile, '$f / f_{wave}$', 'Interpreter', 'latex', 'fontsize', labelFontSize)
    if ismember(DOF, translations)
        ylabel(tile, 'PSD [m$^2$/Hz]', 'Interpreter', 'latex', 'fontsize', labelFontSize)
    else
        % Rotations are in radians in the original tracking signals.
        ylabel(tile, 'PSD [rad$^2$/Hz]', 'Interpreter', 'latex', 'fontsize', labelFontSize)
    end
    linkaxes(h, 'xy')
end

% Results remain in average_spectra, for example:
% average_spectra.Inline.LM5_AK12.pitch_kal.Pxx
% average_spectra.Inline.LM5_AK12.pitch_kal.f_norm
% n_spectra counts profiles; n_per_frequency counts contributions per bin.


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% AVERAGE ACROSS STEEPNESSES AND PLOT
% ONE CURVE PER WAVELENGTH, ARRANGEMENT, AND DOF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

wavelength_spectra = struct;

% Loop through DOFs
for d = 1:length(DOFs)
    DOF = DOFs{d};
    name = DOF_names.(DOF);

    figure('color', 'white', 'units', 'centimeters', ...
        'position', [10,10,20,8], 'name', [name, ' - Wavelength PSD'])
    tile = tiledlayout(1, length(farm_arrangements), ...
        'padding', 'tight', 'TileSpacing', 'compact');
    h = gobjects(1, length(farm_arrangements));

    sgtitle([name, ': averaged across positions, spacings, and steepnesses'], ...
        'fontsize', labelFontSize)

    % Loop through farm arrangements
    for a = 1:length(farm_arrangements)
        arrangement = farm_arrangements{a};

        h(a) = nexttile(tile);
        hold on
        title(arrangement, 'fontsize', labelFontSize)

        % Loop through wavelengths
        for w = 1:length(wavelengths)
            wavelength_name = ['LM', num2str(wavelengths(w))];
            wavelength_value = wavelengths_from_string.(wavelength_name);

            PSD_tmp = [];
            average_frequency = [];

            % Collect the already-averaged spectra for each steepness
            for st = 1:length(wave_steepnesses)
                steep = sprintf('%02d', round(100 * wave_steepnesses(st)));
                wave = [wavelength_name, '_AK', steep];

                if ~isfield(average_spectra, arrangement) || ...
                        ~isfield(average_spectra.(arrangement), wave) || ...
                        ~isfield(average_spectra.(arrangement).(wave), DOF)
                    continue
                end

                result = average_spectra.(arrangement).(wave).(DOF);
                frequency = result.f_norm(:);
                power_spectra = result.Pxx(:);

                % Use the first available steepness's frequency grid
                if isempty(average_frequency)
                    average_frequency = frequency;
                    PSD_tmp = nan(length(frequency), 0);
                end

                % Align grids if necessary, without extrapolation
                if isequal(frequency, average_frequency)
                    PSD_tmp(:,end+1) = power_spectra;
                else
                    PSD_tmp(:,end+1) = interp1(frequency, ...
                        power_spectra, average_frequency, 'linear', nan);
                end
            end

            if isempty(PSD_tmp), continue; end

            % Average linear PSD across available steepnesses
            mean_PSD = mean(PSD_tmp, 2, 'omitnan');

            % Save results
            wavelength_spectra.(arrangement).(wavelength_name).(DOF).f_norm = average_frequency;
            wavelength_spectra.(arrangement).(wavelength_name).(DOF).Pxx = mean_PSD;
            wavelength_spectra.(arrangement).(wavelength_name).(DOF).n_steepnesses = size(PSD_tmp, 2);

            % Plot the wavelength-averaged spectrum
            plot_power = mean_PSD;
            plot_power(plot_power <= 0) = nan;

            plot(average_frequency, plot_power, ...
                'color', colors(w,:), 'linewidth', 1.5, ...
                'DisplayName', sprintf('$\lambda/D = %g$', wavelength_value))
        end

        % Harmonic markers
        xline(0.5:0.5:3, '--', 'color', [0.75,0.75,0.75], ...
            'HandleVisibility', 'off')

        set(gca, 'YScale', 'log', 'fontsize', tickFontSize, ...
            'TickLabelInterpreter', 'latex')
        xlim([0,3])
        box on

        if ~isempty(findobj(h(a), 'Type', 'line'))
            legend('interpreter', 'latex', 'box', 'off', ...
                'location', 'northeast', 'fontsize', tickFontSize)
        end
        hold off
    end

    xlabel(tile, '$f / f_{wave}$', ...
        'Interpreter', 'latex', 'fontsize', labelFontSize)

    if ismember(DOF, translations)
        ylabel(tile, 'PSD [m$^2$/Hz]', ...
            'Interpreter', 'latex', 'fontsize', labelFontSize)
    else
        ylabel(tile, 'PSD [rad$^2$/Hz]', ...
            'Interpreter', 'latex', 'fontsize', labelFontSize)
    end

    linkaxes(h, 'xy')
end


%%% Results are saved like this
% wavelength_spectra.Inline.LM5.pitch_kal


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% AVERAGE INLINE AND STAGGERED SPECTRA
% ONE SPECTRAL CURVE PER WAVELENGTH AND DOF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% combined_spectra = struct;
% 
% % Loop through DOFs
% for d = 1:length(DOFs)
%     DOF = DOFs{d};
%     name = DOF_names.(DOF);
% 
%     figure('color', 'white', 'units', 'centimeters', ...
%         'position', [10,10,13,8], 'name', [name, ' - Combined PSD'])
%     hold on
% 
%     % Loop through wavelengths
%     for w = 1:length(wavelengths)
%         wavelength_name = ['LM', num2str(wavelengths(w))];
%         wavelength_value = wavelengths_from_string.(wavelength_name);
% 
%         PSD_tmp = [];
%         average_frequency = [];
% 
%         % Collect the averaged spectrum from each arrangement
%         for a = 1:length(farm_arrangements)
%             arrangement = farm_arrangements{a};
% 
%             if ~isfield(wavelength_spectra, arrangement) || ...
%                     ~isfield(wavelength_spectra.(arrangement), wavelength_name) || ...
%                     ~isfield(wavelength_spectra.(arrangement).(wavelength_name), DOF)
%                 continue
%             end
% 
%             result = wavelength_spectra.(arrangement).(wavelength_name).(DOF);
%             frequency = result.f_norm(:);
%             power_spectra = result.Pxx(:);
% 
%             % Use the first available arrangement's frequency grid
%             if isempty(average_frequency)
%                 average_frequency = frequency;
%                 PSD_tmp = nan(length(frequency), 0);
%             end
% 
%             % Align grids if necessary, without extrapolation
%             if isequal(frequency, average_frequency)
%                 PSD_tmp(:,end+1) = power_spectra;
%             else
%                 PSD_tmp(:,end+1) = interp1(frequency, ...
%                     power_spectra, average_frequency, 'linear', nan);
%             end
%         end
% 
%         if isempty(PSD_tmp), continue; end
% 
%         % Average linear PSD across available arrangements
%         mean_PSD = mean(PSD_tmp, 2, 'omitnan');
% 
%         % Save results
%         combined_spectra.(wavelength_name).(DOF).f_norm = average_frequency;
%         combined_spectra.(wavelength_name).(DOF).Pxx = mean_PSD;
%         combined_spectra.(wavelength_name).(DOF).n_arrangements = size(PSD_tmp, 2);
% 
%         % Plot
%         plot_power = mean_PSD;
%         plot_power(plot_power <= 0) = nan;
% 
%         plot(average_frequency, plot_power, ...
%             'color', colors(w,:), 'linewidth', 1.5, ...
%             'DisplayName', sprintf('$\\lambda/D = %g$', wavelength_value))
%     end
% 
%     % Harmonic markers
%     xline(0.5:0.5:3, '--', 'color', [0.75,0.75,0.75], ...
%         'HandleVisibility', 'off')
% 
%     set(gca, 'YScale', 'log', 'fontsize', tickFontSize, ...
%         'TickLabelInterpreter', 'latex')
%     xlim([0,3])
%     box on
% 
%     title(name, 'fontsize', labelFontSize)
%     xlabel('$f / f_{wave}$', ...
%         'Interpreter', 'latex', 'fontsize', labelFontSize)
% 
%     if ismember(DOF, translations)
%         ylabel('PSD [m$^2$/Hz]', ...
%             'Interpreter', 'latex', 'fontsize', labelFontSize)
%     else
%         ylabel('PSD [rad$^2$/Hz]', ...
%             'Interpreter', 'latex', 'fontsize', labelFontSize)
%     end
% 
%     if ~isempty(findobj(gca, 'Type', 'line'))
%         legend('interpreter', 'latex', 'box', 'off', ...
%             'location', 'northeast', 'fontsize', tickFontSize)
%     end
%     hold off
% end
% 
% 
% %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % PLOTTING FOR THE PAPER, COMPARING DOFS AND I/S
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% arrangement_linestyles.Inline = '-';
% arrangement_linestyles.Staggered = ':';
% 
% wavelength_colors.LM2 = '#fb5607';
% wavelength_colors.LM3 = '#ff006e';
% wavelength_colors.LM4 = '#8338ec';
% wavelength_colors.LM5 = '#3a86ff';
% 
% clear h
% 
% % Plot per DOF with all wavelengths for both Inline and Staggered
% figure('color', 'white', 'units', 'centimeters', 'Position', [10, 10, 16, 12])
% tiledlayout(2, 3, 'TileSpacing', 'compact', 'padding', 'tight')
% 
% for d = 1:length(DOFs)
%     DOF = DOFs{d};
% 
%     h(d) = nexttile;
%     hold on
% 
%     % Farm arrangements (Inline / Staggered)
%     for a = 1:length(farm_arrangements)
%         arrangement = farm_arrangements{a};
% 
%         % Wavelengths
%         for w = 1:length(wavelengths)
%             wavelength_name = ['LM', num2str(wavelengths(w))];
% 
%             tmp_x = wavelength_spectra.(arrangement).(wavelength_name).(DOF).f_norm;
%             tmp_y = wavelength_spectra.(arrangement).(wavelength_name).(DOF).Pxx;
% 
%             plot(tmp_x, tmp_y, 'linewidth', 2, ...
%                  'linestyle', arrangement_linestyles.(arrangement), ...
%                  'color', wavelength_colors.(wavelength_name))
%         end
%     end
%     hold off
%     yscale('log')
%     xlim([0, 2.25])
%     title(DOF_names.(DOF), 'interpreter', 'latex')
% 
% end
% 
% linkaxes(h, 'x')
% linkaxes(h(1:3), 'y')
% linkaxes(h(4:6), 'y')




%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING FOR THE PAPER, COMPARING DOFS AVERAGED OVER I/S
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

wavelength_colors.LM2 = '#ffbe0b';
wavelength_colors.LM3 = '#fb5607';
wavelength_colors.LM4 = '#ff006e';
wavelength_colors.LM5 = '#8338ec';

band_half_width = 0.10;       % Integrate peak +/- this value

harmonic_shaded_color = '#2b2d42';
subharmonic_shaded_color = '#8d99ae';

clear h

% Plot per DOF with all wavelengths for both Inline and Staggered
clc; close all
fig = figure('color', 'white', 'units', 'centimeters', 'Position', [10, 10, 16, 7.5]);
tile = tiledlayout(2, 3, 'TileSpacing', 'tight', 'padding', 'tight');

for d = 1:length(DOFs)
    DOF = DOFs{d};

    h(d) = nexttile;
    set(h(d), 'FontSize', tickFontSize)
    set(h(d), 'TickLabelInterpreter', 'latex');
    hold on
    
    % Wavelengths
    for w = 1:length(wavelengths)
        wavelength_name = ['LM', num2str(wavelengths(w))];

        tmp_x = combined_spectra.(wavelength_name).(DOF).f_norm;
        tmp_y = combined_spectra.(wavelength_name).(DOF).Pxx;

        plot(tmp_x, tmp_y, 'linewidth', 1.5, ...
             'linestyle', '-', ...
             'color', wavelength_colors.(wavelength_name), ...
             'HandleVisibility', 'off')

    end
    hold off
    box on
    yscale('log')
    xlim([0, 2.25])
    
    title_x_location = 0.04;
    if d < 4
        text(title_x_location, 5E-10, DOF_names.(DOF), 'interpreter', 'latex', 'fontsize', tickFontSize)
        ylim([1E-10, 1E-2])
    elseif d > 3
        text(title_x_location, 5E-4, DOF_names.(DOF), 'interpreter', 'latex', 'fontsize', tickFontSize)
        ylim([1E-4, 1E3])
    end

    % Mark harmonics and sub-harmonics
    xline([1,2], 'linestyle', '-', 'color', 'black', 'LineWidth', 0.5, 'layer', 'bottom', 'Alpha', 0.5, 'HandleVisibility', 'off')
    xline([0.5, 1.5], 'linestyle', '--', 'color', 'black', 'LineWidth', 0.5, 'layer', 'bottom', 'Alpha', 0.5, 'HandleVisibility', 'off')

    % Mark integrated intervales
    bands = [[0.5 - band_half_width, 0.5 + band_half_width], 
             [1 - band_half_width, 1 + band_half_width], 
             [1.5 - band_half_width, 1.5 + band_half_width], 
             [2 - band_half_width, 2 + band_half_width]];

    colors = {harmonic_shaded_color, ...
              subharmonic_shaded_color, ...
              harmonic_shaded_color, ...
              subharmonic_shaded_color};


    % Shade between x1 and x2 across the full y-axis
    yl = ylim;    
    for i = 1:size(bands,1)
        x1 = bands(i, 1);
        x2 = bands(i, 2);

        P = patch([x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], [0.8 0.9 1], ...
              'FaceColor', colors{i}, ...
              'EdgeColor', 'none', ...
              'FaceAlpha', 0.1, 'Handlevisibility', 'off');
        uistack(P, 'bottom')
    end

    if d < 4
        xticklabels({})
    end

    if ~ismember(d, [1,4])
        yticklabels({})
    end

    if d == 1
        ylabel('PSD [m$^2$ / Hz]', 'Interpreter','latex', 'fontsize', labelFontSize)
    end

    if d == 4
        ylabel('PSD [rad$^2$ / Hz]', 'Interpreter','latex', 'fontsize', labelFontSize)
    end
   
end

% Legend
hold on
for w = 1:length(wavelengths)
    wavelength_name = ['LM', num2str(wavelengths(w))];
    label = sprintf('$\\lambda = %1.0fD$', wavelengths(w));

    plot(nan, nan, 'linewidth', 2, ...
         'linestyle', '-', ...
         'color', wavelength_colors.(wavelength_name), ...
         'DisplayName', label)
end
hold off

leg = legend('interpreter', 'latex', 'orientation', 'horizontal', 'fontsize', tickFontSize, 'box', 'off');
leg.Layout.Tile = 'north';
leg.IconColumnWidth = 15;

xlabel(tile, '$f \mathbin{/} f_{wave}$', 'Interpreter','latex', 'fontsize', labelFontSize)

linkaxes(h, 'x')
linkaxes(h(1:3), 'y')
linkaxes(h(4:6), 'y')



% Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_FullyAveragedSpectra.pdf';
% pause(3)
% exportgraphics(fig, fullfile(figure_folder, filename), 'resolution', 600)
% close all





%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% HARMONIC / SUBHARMONIC POWER RATIO
% GROUPED BARS: DOF AND WAVELENGTH
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ratio_wavelengths = [2,3,4,5];

% Frequency limits and integration bands, in f / f_wave
frequency_limit = 2.25;
% band_half_width = 0.10;       % Integrate peak +/- this value

harmonic_centers = 1:floor(frequency_limit);
subharmonic_centers = 0.5:1:frequency_limit;

% Rows = DOFs, columns = wavelengths
harmonic_power = nan(length(DOFs), length(ratio_wavelengths));
subharmonic_power = nan(size(harmonic_power));
power_ratio = nan(size(harmonic_power));

% Loop through DOFs
for d = 1:length(DOFs)
    DOF = DOFs{d};

    % Loop through wavelengths
    for w = 1:length(ratio_wavelengths)
        wavelength_name = ['LM', num2str(ratio_wavelengths(w))];

        if ~isfield(combined_spectra, wavelength_name) || ...
                ~isfield(combined_spectra.(wavelength_name), DOF)
            continue
        end

        result = combined_spectra.(wavelength_name).(DOF);
        frequency = result.f_norm(:);
        power_spectra = result.Pxx(:);

        % First group = harmonics; second group = subharmonics
        peak_groups = {harmonic_centers, subharmonic_centers};
        integrated_power = nan(1,2);

        for g = 1:length(peak_groups)
            peak_centers = peak_groups{g};
            band_power = nan(size(peak_centers));

            for p = 1:length(peak_centers)
                lower_frequency = max(0, ...
                    peak_centers(p) - band_half_width);
                upper_frequency = min(frequency_limit, ...
                    peak_centers(p) + band_half_width);

                % Require coverage of the entire integration band
                if frequency(1) > lower_frequency || ...
                        frequency(end) < upper_frequency
                    continue
                end

                % Include exact band edges by linear interpolation
                selection = frequency > lower_frequency & ...
                            frequency < upper_frequency;

                band_frequency = [lower_frequency; ...
                    frequency(selection); upper_frequency];

                band_PSD = interp1(frequency, power_spectra, ...
                    band_frequency, 'linear', nan);

                % Do not integrate across missing data
                if any(~isfinite(band_PSD)), continue; end

                band_power(p) = trapz(band_frequency, band_PSD);
            end

            % Require all peaks in the group to be available
            if all(isfinite(band_power))
                integrated_power(g) = sum(band_power);
            end
        end

        harmonic_power(d,w) = integrated_power(1);
        subharmonic_power(d,w) = integrated_power(2);

        if isfinite(integrated_power(1)) && integrated_power(2) > 0
            power_ratio(d,w) = integrated_power(1) / integrated_power(2);
        end
    end
end



% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT GROUPED BAR CHART
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

bar_colors = lines(length(ratio_wavelengths));
motion_labels = cellfun(@(DOF) DOF_names.(DOF), ...
    DOFs, 'UniformOutput', false);


clc; close all
fig = figure('color', 'white', 'units', 'centimeters', 'position', [10,10,16,4]);
tiledlayout(1, 1, 'padding', 'tight')
nexttile

b = bar(1:length(DOFs), power_ratio, 'grouped', 'HandleVisibility', 'off');
hold on

for w = 1:length(ratio_wavelengths)
    % b(w).FaceColor = bar_colors(w,:);
    
    wavelength_name = ['LM', num2str(wavelengths(w))];
    b(w).FaceColor = wavelength_colors.(wavelength_name);
    b(w).EdgeColor = 'none';
    b(w).DisplayName = sprintf('$\\lambda/D = %g$', ...
        ratio_wavelengths(w));
end

% Equal harmonic and subharmonic power
yline(1, '--k', 'HandleVisibility', 'off', 'linewidth', 1.25, 'alpha', 0.5, 'layer', 'top')

set(gca, 'XTick', 1:length(DOFs), ...
    'XTickLabel', motion_labels, ...
    'TickLabelInterpreter', 'latex', ...
    'fontsize', tickFontSize)

% xlabel('Degree of freedom', ...
%     'Interpreter', 'latex', 'fontsize', labelFontSize)

% ylabel('$P_{\mathrm{harmonic}} / P_{\mathrm{subharmonic}}$', ...
%     'Interpreter', 'latex', 'fontsize', labelFontSize)
ylabel('$P_{\mathrm{h}} \mathbin{/} P_{\mathrm{sh}}$', ...
    'Interpreter', 'latex', 'fontsize', labelFontSize)


% Legend
hold on
for w = 1:length(wavelengths)
    wavelength_name = ['LM', num2str(wavelengths(w))];
    label = sprintf('$\\lambda = %1.0fD$', wavelengths(w));

    plot(nan, nan, 'linewidth', 2, ...
         'linestyle', '-', ...
         'color', wavelength_colors.(wavelength_name), ...
         'DisplayName', label)
end
hold off

leg = legend('interpreter', 'latex', 'orientation', 'horizontal', 'fontsize', tickFontSize, 'box', 'off', 'location', 'north');
% leg.Layout.Tile = 'north';
leg.IconColumnWidth = 15;

box on
hold off
yscale('log')
ylim([1E-3, 1E3])
grid on



% % Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_HarmonicVsSubharmonic.pdf';
% pause(3)
% exportgraphics(fig, fullfile(figure_folder, filename), 'resolution', 600)
% close all





%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTION: WELCH POWER SPECTRAL DENSITY
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function psd_out = compute_welch_psd(signal, fs, f_wave, options)
% Same Hamming window, detrending, and overlap as the original script.
% If data contain NaN/Inf, use the longest continuous finite segment.
% Dropping isolated samples would change the time spacing.

    psd_out = [];
    if ~isnumeric(signal) || ~isreal(signal) || ...
            ~isvector(signal) || isempty(signal)
        return
    end
    signal = double(signal(:));

    % Keep the longest continuous valid segment
    valid = isfinite(signal);
    edges = diff([false; valid; false]);
    starts = find(edges == 1);
    stops = find(edges == -1) - 1;
    if isempty(starts), return; end
    [~, longest] = max(stops - starts + 1);
    signal = signal(starts(longest):stops(longest));
    N = length(signal);
    if N < 4, return; end

    % Detrend the signal before computing Welch's PSD
    switch options.detrend
        case 'linear'
            signal = detrend(signal, 'linear');
        case 'constant'
            signal = detrend(signal, 'constant');
        case 'none'
            % Keep the original signal
    end

    % Window spans the selected number of wave periods
    window_len = round(options.n_periods * fs / f_wave);
    if window_len > N
        window_len = floor(N / 4);
    end
    if window_len < 4, return; end
    n_overlap = round(options.overlap * window_len);

    [Pxx, f] = pwelch(signal, hamming(window_len), n_overlap, [], fs);

    psd_out.f = f;
    psd_out.f_norm = f / f_wave;
    psd_out.Pxx = Pxx;
end


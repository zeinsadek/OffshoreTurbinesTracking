%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OFFSHORE TURBINES: INTRA-TURBINE MAGNITUDE-SQUARED COHERENCE
% ALL 15 UNIQUE DOF PAIRS; INDIVIDUAL AND WAVELENGTH-AVERAGED SPECTRA
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run this script directly. Requires Signal Processing Toolbox.
% Reuses full_tracking if it is already in the workspace; otherwise loads it.
% No-wave cases are excluded, as in the supplied wave-PSD script.
%
% Welch settings match compute_welch_psd in the supplied PSD script:
% fs = 30 Hz; Hamming window spanning 24 wave periods; 50% overlap;
% linear detrending of the retained record; nfft = [] (MATLAB default).
%
% COMPUTATION: every available turbine and every unordered DOF pair.
% AVERAGING: individual MSC -> turbines/spacings -> steepness -> arrangement.
% This is a descriptive average of within-turbine coherence, NOT coherence
% of averaged signals, pooled cross-spectra, or inter-turbine synchronization.
%
% Outputs in the workspace:
% msc_spectra.Inline.SX50.LM5_AK12(7).pitch_kal__yaw_kal
% average_msc.Inline.LM5_AK12.pitch_kal__yaw_kal
% wavelength_msc.Inline.LM5.pitch_kal__yaw_kal
% combined_msc.LM5.pitch_kal__yaw_kal
% msc_qc: acceptance, sample interval, window counts, and shortened windows.
% pair_catalog: names and ordering of all 15 pairs.
%
% Individual results include MSC, Pxx, Pyy, Pxy and phase_rad.
% phase_rad = angle(cpsd(DOF1,DOF2)); it is NOT averaged across cases.

close all; clc;

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS AND NAMING CONVENTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

offshore_path = "/Users/zeinsadek/Desktop/Experiments/Offshore";
harmonic_cutoff = 5;

farm_arrangements = {'Inline', 'Staggered'};
farm_spacings = [5, 4.5, 4, 3.5, 3];
wavelengths = [2, 3, 4, 5];    % Add 25 and 33 for the SX50-only cases.
wave_steepnesses = [0.06, 0.09, 0.12];

% All turbines are COMPUTED regardless of this selection.
% This setting selects turbines included in summaries and figures only.
turbine_selection = 'turbines';  % 'turbines' or 'centers'
turbine_catalog.Inline.centers = [2, 5, 8, 10];
turbine_catalog.Staggered.centers = [2, 4, 7, 9];
turbine_catalog.Inline.turbines = 1:12;
turbine_catalog.Staggered.turbines = 1:10;

wavelengths_from_string = struct('LM2', 2, 'LM25', 2.5, ...
    'LM3', 3, 'LM33', 5/1.5, 'LM4', 4, 'LM5', 5);
forcing_frequencies = struct('LM2', 2.2813, 'LM25', 2.0402, ...
    'LM3', 1.8617, 'LM33', 1.7651, 'LM4', 1.6075, 'LM5', 1.4273);

DOFs = {'x_kal', 'y_kal', 'z_kal', 'roll_kal', 'pitch_kal', 'yaw_kal'};
DOF_names = {'Surge', 'Heave', 'Sway', 'Roll', 'Pitch', 'Yaw'};

sampling_frequency = 30;
psd_options.n_periods = 24;
psd_options.overlap = 0.5;
psd_options.detrend = 'linear';
psd_options.min_windows = 2; % A single window gives trivial MSC = 1.

% Short-record fallback matches the PSD script: floor(N/4) if the requested
% window exceeds the common valid record. Such results are flagged in QC.
% Set true to omit these lower-resolution results from SUMMARY curves only.
exclude_shortened_windows_from_averages = false;

tickFontSize = 8;
labelFontSize = 10;
frequency_limit = 2.25;      % Plot range in f/f_wave; full spectra are kept.
selected_pair_names = {'x_kal__pitch_kal', ...
    'y_kal__pitch_kal', 'pitch_kal__yaw_kal'};

plot_all_pairs = true;      % One 3-by-5 overview, all 15 pairs.
plot_selected_pairs = true; % Compact figure for the pairs listed above.
plot_arrangement_check = true; % Solid Inline, dashed Staggered, all pairs.
plot_steepness_check = false;   % 15 pair figures, layouts in separate panels.
show_case_spread = false;   % Raw-case IQR behind the COMBINED mean curves.
% The IQR is descriptive spread across turbine/case spectra, NOT a CI.

save_results = false;
export_figures = false;
output_folder = fullfile(offshore_path, ...
    'Publishing/PowerMotion/Tracking/Results');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% IMPORT TRACKING AND DEFINE THE 15 PAIRS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

assert(exist('mscohere', 'file') ~= 0 && exist('cpsd', 'file') ~= 0, ...
    'This script requires Signal Processing Toolbox.');
assert(ismember(turbine_selection, {'turbines', 'centers'}), ...
    'turbine_selection must be turbines or centers.');

if ~exist('full_tracking', 'var') || ~isstruct(full_tracking)
    tracking_file = fullfile(offshore_path, 'Tracking/Data/Matfiles/AllData', ...
        sprintf('OffshoreTracking_AllDataCombined_SavitskyGolay_Cutoff_%1.0f.mat', ...
        harmonic_cutoff));
    assert(isfile(tracking_file), 'Tracking file not found: %s', tracking_file);
    fprintf('Loading tracking data...\n')
    loaded = load(tracking_file, 'tracking');
    full_tracking = loaded.tracking;
    clear loaded
else
    fprintf('Using full_tracking already in the workspace.\n')
end

pair_indices = nchoosek(1:length(DOFs), 2);
pair_names = cell(size(pair_indices, 1), 1);
pair_labels = cell(size(pair_names));
for p = 1:size(pair_indices, 1)
    i = pair_indices(p, 1);
    j = pair_indices(p, 2);
    pair_names{p} = [DOFs{i}, '__', DOFs{j}];
    pair_labels{p} = [DOF_names{i}, ' - ', DOF_names{j}];
end
pair_catalog = table(string(pair_names), ...
    string(DOFs(pair_indices(:,1))).', string(DOFs(pair_indices(:,2))).', ...
    string(pair_labels), 'VariableNames', {'Pair', 'DOF1', 'DOF2', 'Label'});

% Keep the same wavelength palette as the final PSD figure.
colors = lines(length(wavelengths));
paper_colors = struct('LM2', [1,190/255,11/255], ...
    'LM3', [251/255,86/255,7/255], 'LM4', [1,0,110/255], ...
    'LM5', [131/255,56/255,236/255]);
for w = 1:length(wavelengths)
    key = ['LM', num2str(wavelengths(w))];
    assert(isfield(forcing_frequencies, key), 'Unknown wavelength: %s', key);
    if isfield(paper_colors, key), colors(w,:) = paper_colors.(key); end
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COMPUTE EACH TURBINE / CASE / DOF PAIR BEFORE ANY AVERAGING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

msc_spectra = struct;
qc_records = struct('Arrangement', {}, 'Spacing', {}, 'Wave', {}, ...
    'Turbine', {}, 'Pair', {}, 'Accepted', {}, 'Reason', {}, ...
    'Ntotal', {}, 'Nused', {}, 'FirstSample', {}, 'LastSample', {}, ...
    'WindowLength', {}, 'Nwindows', {}, 'ShortenedWindow', {});

fprintf('\nComputing all 15 motion-pair MSC spectra...\n')
for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking, arrangement), continue; end

    for s = 1:length(farm_spacings)
        spacing = ['SX', num2str(round(10*farm_spacings(s)))];
        if ~isfield(full_tracking.(arrangement), spacing), continue; end

        for w = 1:length(wavelengths)
            wavelength_name = ['LM', num2str(wavelengths(w))];
            wave_frequency = forcing_frequencies.(wavelength_name);

            for st = 1:length(wave_steepnesses)
                wave = sprintf('%s_AK%02d', wavelength_name, ...
                    round(100*wave_steepnesses(st)));
                if ~isfield(full_tracking.(arrangement).(spacing), wave)
                    continue
                end
                case_data = full_tracking.(arrangement).(spacing).(wave);
                if ~isstruct(case_data) || isempty(case_data), continue; end
                n_accepted = 0;

                for turbine = 1:numel(case_data)
                    for p = 1:length(pair_names)
                        DOF1 = DOFs{pair_indices(p,1)};
                        DOF2 = DOFs{pair_indices(p,2)};
                        pair = pair_names{p};
                        signal1 = []; signal2 = [];
                        if isfield(case_data(turbine), DOF1)
                            signal1 = case_data(turbine).(DOF1);
                        end
                        if isfield(case_data(turbine), DOF2)
                            signal2 = case_data(turbine).(DOF2);
                        end

                        result = compute_welch_msc(signal1, signal2, ...
                            sampling_frequency, wave_frequency, psd_options);
                        msc_spectra.(arrangement).(spacing).(wave)(turbine).(pair) = result;
                        n_accepted = n_accepted + result.accepted;

                        qc_records(end+1) = struct( ...
                            'Arrangement', string(arrangement), ...
                            'Spacing', string(spacing), 'Wave', string(wave), ...
                            'Turbine', turbine, 'Pair', string(pair), ...
                            'Accepted', result.accepted, 'Reason', result.reason, ...
                            'Ntotal', result.n_total, 'Nused', result.n_used, ...
                            'FirstSample', result.first_sample, ...
                            'LastSample', result.last_sample, ...
                            'WindowLength', result.window_length, ...
                            'Nwindows', result.n_windows, ...
                            'ShortenedWindow', result.shortened_window); %#ok<SAGROW>
                    end
                end
                fprintf('%s %s %s: %d/%d pair spectra accepted\n', ...
                    arrangement, spacing, wave, n_accepted, ...
                    numel(case_data)*length(pair_names))
            end
        end
    end
end

assert(~isempty(qc_records), 'No matching wave cases found.');
msc_qc = struct2table(qc_records);
assert(any(msc_qc.Accepted), 'No usable pairs found. Inspect msc_qc.Reason.');
fprintf('\nAccepted %d/%d pair spectra; %d use shortened windows.\n', ...
    sum(msc_qc.Accepted), height(msc_qc), ...
    sum(msc_qc.Accepted & msc_qc.ShortenedWindow))

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DESCRIPTIVE AVERAGES: MATCH THE PSD SCRIPT'S GROUPING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% First: equal weight per accepted turbine/spacing spectrum.
% Then: equal weight per available steepness mean.
% Finally: equal weight per available arrangement mean.
% Missing groups are omitted and their absence is reported through counts.
% Grids are aligned within each wavelength without extrapolation.
% No phase angles or complex cross-spectra are averaged here.

average_msc = struct;
wavelength_msc = struct;
combined_msc = struct;

for w = 1:length(wavelengths)
    wavelength_name = ['LM', num2str(wavelengths(w))];
    wave_frequency = forcing_frequencies.(wavelength_name);

    for p = 1:length(pair_names)
        pair = pair_names{p};
        arrangement_items = {};
        all_individual_items = {};

        for a = 1:length(farm_arrangements)
            arrangement = farm_arrangements{a};
            selected_turbines = turbine_catalog.(arrangement).(turbine_selection);
            steepness_items = {};
            if ~isfield(msc_spectra, arrangement), continue; end

            for st = 1:length(wave_steepnesses)
                wave = sprintf('%s_AK%02d', wavelength_name, ...
                    round(100*wave_steepnesses(st)));
                individual_items = {};
                n_spacings = 0;

                for s = 1:length(farm_spacings)
                    spacing = ['SX', num2str(round(10*farm_spacings(s)))];
                    if ~isfield(msc_spectra.(arrangement), spacing) || ...
                            ~isfield(msc_spectra.(arrangement).(spacing), wave)
                        continue
                    end
                    case_spectra = msc_spectra.(arrangement).(spacing).(wave);
                    n_before = length(individual_items);

                    for turbine = selected_turbines
                        if turbine > numel(case_spectra) || ...
                                ~isfield(case_spectra(turbine), pair)
                            continue
                        end
                        result = case_spectra(turbine).(pair);
                        if ~result.accepted, continue; end
                        if exclude_shortened_windows_from_averages && ...
                                result.shortened_window
                            continue
                        end
                        individual_items{end+1} = result; %#ok<SAGROW>
                    end
                    n_spacings = n_spacings + (length(individual_items) > n_before);
                end

                if isempty(individual_items), continue; end
                result = average_msc_items(individual_items, wave_frequency);
                result.n_spacings = n_spacings;
                average_msc.(arrangement).(wave).(pair) = result;
                steepness_items{end+1} = result; %#ok<SAGROW>
                all_individual_items = [all_individual_items, individual_items]; %#ok<AGROW>
            end

            if isempty(steepness_items), continue; end
            result = average_msc_items(steepness_items, wave_frequency);
            result.n_steepnesses = length(steepness_items);
            wavelength_msc.(arrangement).(wavelength_name).(pair) = result;
            arrangement_items{end+1} = result; %#ok<SAGROW>
        end

        if isempty(arrangement_items), continue; end
        result = average_msc_items(arrangement_items, wave_frequency);
        result.n_arrangements = length(arrangement_items);

        % Descriptive distribution of INDIVIDUAL turbine/case MSC values.
        % These quantiles use equal individual-spectrum weights; the main
        % mean above balances steepness and arrangement as in the PSD script.
        pooled = average_msc_items(all_individual_items, wave_frequency);
        result.case_median = interp1(pooled.f_norm, pooled.group_median, ...
            result.f_norm, 'linear', nan);
        result.case_p25 = interp1(pooled.f_norm, pooled.group_p25, ...
            result.f_norm, 'linear', nan);
        result.case_p75 = interp1(pooled.f_norm, pooled.group_p75, ...
            result.f_norm, 'linear', nan);
        combined_msc.(wavelength_name).(pair) = result;
    end
end

assert(~isempty(fieldnames(combined_msc)), ...
    'No spectra available for the selected summary turbines/options.');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTS: COMBINED WAVELENGTH CURVES AND GROUP CHECKS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

msc_figures = struct;
if plot_all_pairs
    msc_figures.all_pairs = plot_msc_summary(combined_msc, pair_names, ...
        pair_labels, wavelengths, wavelengths_from_string, colors, ...
        frequency_limit, tickFontSize, labelFontSize, show_case_spread, 5);
    msc_figures.all_pairs.Name = 'All 15 DOF pairs - mean individual MSC';
end

if plot_selected_pairs
    [found, selection] = ismember(selected_pair_names, pair_names);
    assert(all(found), 'A selected_pair_names entry does not match pair_catalog.');
    msc_figures.selected_pairs = plot_msc_summary(combined_msc, ...
        pair_names(selection), pair_labels(selection), wavelengths, ...
        wavelengths_from_string, colors, frequency_limit, ...
        tickFontSize, labelFontSize, show_case_spread, length(selection));
    msc_figures.selected_pairs.Name = 'Selected DOF pairs - mean individual MSC';
end

if plot_arrangement_check
    fig = figure('Color', 'white', 'Units', 'centimeters', ...
        'Position', [5,5,26,15], 'Name', 'MSC - check Inline versus Staggered');
    tile = tiledlayout(3,5,'TileSpacing','compact','Padding','compact');
    styles = {'-', '--'};
    for p = 1:length(pair_names)
        ax = nexttile(tile); hold(ax,'on');
        for a = 1:length(farm_arrangements)
            arrangement = farm_arrangements{a};
            if ~isfield(wavelength_msc, arrangement), continue; end
            for w = 1:length(wavelengths)
                key = ['LM', num2str(wavelengths(w))];
                if ~isfield(wavelength_msc.(arrangement), key) || ...
                        ~isfield(wavelength_msc.(arrangement).(key), pair_names{p})
                    continue
                end
                r = wavelength_msc.(arrangement).(key).(pair_names{p});
                plot(ax,r.f_norm,r.MSC,'Color',colors(w,:), ...
                    'LineStyle',styles{a},'LineWidth',1.1, ...
                    'DisplayName',sprintf('%s, lambda/D = %g', ...
                    arrangement,wavelengths_from_string.(key)));
            end
        end
        format_msc_axis(ax,pair_labels{p},frequency_limit,tickFontSize);
        if p == 1, legend(ax,'Location','best','FontSize',6,'Box','off'); end
    end
    xlabel(tile,'$f/f_{wave}$','Interpreter','latex','FontSize',labelFontSize)
    ylabel(tile,'Mean magnitude-squared coherence','FontSize',labelFontSize)
    msc_figures.arrangement_check = fig;
end

if plot_steepness_check
    styles = {'-', '--', ':'};
    for p = 1:length(pair_names)
        figure('Color','white','Units','centimeters','Position',[5,5,24,9], ...
            'Name',[pair_labels{p}, ' - check steepness']);
        tile = tiledlayout(1,length(farm_arrangements), ...
            'TileSpacing','compact','Padding','compact');
        for a = 1:length(farm_arrangements)
            arrangement = farm_arrangements{a};
            ax = nexttile(tile); hold(ax,'on');
            if isfield(average_msc,arrangement)
                for w = 1:length(wavelengths)
                    key = ['LM',num2str(wavelengths(w))];
                    for st = 1:length(wave_steepnesses)
                        wave = sprintf('%s_AK%02d',key,round(100*wave_steepnesses(st)));
                        if ~isfield(average_msc.(arrangement),wave) || ...
                                ~isfield(average_msc.(arrangement).(wave),pair_names{p})
                            continue
                        end
                        r = average_msc.(arrangement).(wave).(pair_names{p});
                        plot(ax,r.f_norm,r.MSC,'Color',colors(w,:), ...
                            'LineStyle',styles{st},'LineWidth',1.2, ...
                            'DisplayName',sprintf('lambda/D = %g, ak = %.2f', ...
                            wavelengths_from_string.(key),wave_steepnesses(st)));
                    end
                end
            end
            format_msc_axis(ax,[pair_labels{p}, ': ', arrangement], ...
                frequency_limit,tickFontSize);
            legend(ax,'Location','best','Box','off','FontSize',6)
        end
        xlabel(tile,'$f/f_{wave}$','Interpreter','latex','FontSize',labelFontSize)
        ylabel(tile,'Mean magnitude-squared coherence','FontSize',labelFontSize)
    end
end



%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MSC PLOTS WITH DIMENSIONAL FREQUENCY
% 1: ALL PAIRS, COMBINED ARRANGEMENTS
% 2: SELECTED PAIRS, COMBINED ARRANGEMENTS
% 3: ALL PAIRS, INLINE / STAGGERED SEPARATELY
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

frequency_limit_Hz = 5.5;         % Use 3 Hz to zoom into the lower frequencies
reference_frequencies_Hz = [1.5, 2.5];

[found, selected_indices] = ismember(selected_pair_names, pair_names);
assert(all(found), 'Check selected_pair_names against pair_names.');

plot_pair_indices = {1:length(pair_names), ...
                     selected_indices, ...
                     1:length(pair_names)};

figure_names = {'All pairs - dimensional MSC', ...
                'Selected pairs - dimensional MSC', ...
                'Inline versus Staggered - dimensional MSC'};

msc_dimensional_figures = gobjects(1,3);

for figure_number = 1:3

    indices = plot_pair_indices{figure_number};

    if figure_number == 2
        nCols = length(indices);
    else
        nCols = 5;
    end
    nRows = ceil(length(indices)/nCols);

    % First two figures combine arrangements; third separates them.
    if figure_number < 3
        arrangements_to_plot = {'Combined'};
        arrangement_styles = {'-'};
    else
        arrangements_to_plot = farm_arrangements;
        arrangement_styles = {'-', '--'};
    end

    fig = figure('color', 'white', 'units', 'centimeters', ...
        'position', [5, 5, max(16,5*nCols), max(5,4.5*nRows)], ...
        'name', figure_names{figure_number});

    msc_dimensional_figures(figure_number) = fig;

    tile = tiledlayout(nRows, nCols, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    axes_handles = gobjects(1,length(indices));
    legend_handles = gobjects(length(arrangements_to_plot),length(wavelengths));
    legend_labels = cell(size(legend_handles));

    for panel = 1:length(indices)

        p = indices(panel);
        pair = pair_names{p};

        ax = nexttile(tile);
        axes_handles(panel) = ax;
        hold(ax, 'on')

        for a = 1:length(arrangements_to_plot)
            arrangement = arrangements_to_plot{a};

            for w = 1:length(wavelengths)
                wavelength_name = ['LM', num2str(wavelengths(w))];

                % Retrieve the appropriate already-computed spectrum.
                if figure_number < 3
                    if ~isfield(combined_msc, wavelength_name) || ...
                       ~isfield(combined_msc.(wavelength_name), pair)
                        continue
                    end

                    r = combined_msc.(wavelength_name).(pair);
                else
                    if ~isfield(wavelength_msc, arrangement) || ...
                       ~isfield(wavelength_msc.(arrangement), wavelength_name) || ...
                       ~isfield(wavelength_msc.(arrangement).(wavelength_name), pair)
                        continue
                    end

                    r = wavelength_msc.(arrangement).(wavelength_name).(pair);
                end

                % Dimensional frequency in Hz.
                frequency = r.f(:);

                % Optional individual-case IQR for combined curves.
                if figure_number < 3 && show_case_spread
                    good = frequency <= frequency_limit_Hz & ...
                           isfinite(r.case_p25(:)) & ...
                           isfinite(r.case_p75(:));

                    xx = frequency(good);
                    lower = r.case_p25(good);
                    upper = r.case_p75(good);

                    fill(ax, [xx; flipud(xx)], ...
                        [lower(:); flipud(upper(:))], colors(w,:), ...
                        'FaceAlpha', 0.10, 'EdgeColor', 'none', ...
                        'HandleVisibility', 'off');
                end

                plot(ax, frequency, r.MSC, ...
                    'color', colors(w,:), ...
                    'linestyle', arrangement_styles{a}, ...
                    'linewidth', 1.5, ...
                    'HandleVisibility', 'off');

                % Keep every legend handle on the first axes.
                if ~isgraphics(legend_handles(a,w))
                    legend_handles(a,w) = plot(axes_handles(1), nan, nan, ...
                        'color', colors(w,:), ...
                        'linestyle', arrangement_styles{a}, ...
                        'linewidth', 1.5);

                    if figure_number < 3
                        legend_labels{a,w} = sprintf( ...
                            '$\\lambda/D = %g$', ...
                            wavelengths_from_string.(wavelength_name));
                    else
                        legend_labels{a,w} = sprintf( ...
                            '%s, $\\lambda/D = %g$', arrangement, ...
                            wavelengths_from_string.(wavelength_name));
                    end
                end
            end
        end

        % Fixed physical-frequency references.
        for f_reference = reference_frequencies_Hz
            xline(ax, f_reference, '--', ...
                'color', [0.45,0.45,0.45], ...
                'linewidth', 0.8, 'HandleVisibility', 'off');
        end

        xlim(ax, [0, frequency_limit_Hz])
        ylim(ax, [0,1])
        xticks(ax, 0:1:frequency_limit_Hz)
        yticks(ax, 0:0.25:1)

        set(ax, 'fontsize', tickFontSize, ...
            'TickLabelInterpreter', 'latex', 'Box', 'on')

        title(ax, pair_labels{p}, ...
            'Interpreter', 'none', 'fontsize', tickFontSize)
    end

    xlabel(tile, '$f$ [Hz]', ...
        'Interpreter', 'latex', 'fontsize', labelFontSize)

    ylabel(tile, 'Mean magnitude-squared coherence', ...
        'fontsize', labelFontSize)

    available = isgraphics(legend_handles);
    if any(available(:))
        leg = legend(axes_handles(1), ...
            legend_handles(available), legend_labels(available), ...
            'Interpreter', 'latex', 'Orientation', 'horizontal', ...
            'NumColumns', length(wavelengths), ...
            'fontsize', tickFontSize, 'Box', 'off');

        leg.Layout.Tile = 'north';
    end

    linkaxes(axes_handles, 'xy')
end


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT SPECIFICALLY FOR PAPER
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

selected_pair_names = {'x_kal__pitch_kal', ...
                       'y_kal__pitch_kal', ...
                       'pitch_kal__yaw_kal'}; %, ...
                       % 'z_kal__roll_kal'};

titles = {'Surge--Pitch', ...
          'Heave--Pitch', ...
          'Pitch--Yaw'};

tickFontSize = 8;
labelFontSize = 10;

clc; close all
fig = figure('color', 'white', 'units', 'centimeters', 'position', [10, 10, 16, 5]);
tile = tiledlayout(1, length(selected_pair_names), 'padding', 'tight', 'tilespacing', 'tight');

for i = 1:length(selected_pair_names)
    pair_name = selected_pair_names{i};

    h(i) = nexttile;
    set(h(i), 'FontSize', tickFontSize)
    set(h(i), 'TickLabelInterpreter', 'latex');
    hold on
    for w = 1:length(wavelengths)
        wavelength_name = ['LM', num2str(wavelengths(w))];
        plot(combined_msc.(wavelength_name).(pair_name).f_norm, combined_msc.(wavelength_name).(pair_name).MSC, ...
             'linewidth', 1.2, 'color', colors(w,:), 'HandleVisibility', 'off')
    end
    hold off
    box on
    grid on

    text(0.1, 1.1, titles{i}, 'fontsize', tickFontSize, 'interpreter', 'latex')

    yticks(0.2:0.2:1)
    if i > 1
        yticklabels({})
    end
end

% Legend
hold on
for w = 1:length(wavelengths)
    wavelength_name = ['LM', num2str(wavelengths(w))];
    label = sprintf('$\\lambda = %1.0fD$', wavelengths(w));

    plot(nan, nan, 'linewidth', 2, ...
         'linestyle', '-', ...
         'color', colors(w,:), ...
         'DisplayName', label)
end
hold off

leg = legend('interpreter', 'latex', 'orientation', 'horizontal', 'fontsize', tickFontSize, 'box', 'off');
leg.Layout.Tile = 'north';
leg.IconColumnWidth = 15;

xlabel(tile, '$f \mathbin{/} f_{wave}$', 'Interpreter','latex', 'fontsize', labelFontSize)
ylabel(tile, sprintf('Magnitude--squared\ncoherence'), 'Interpreter','latex', 'fontsize', labelFontSize)

linkaxes(h, 'xy')
xlim([0, 2.25])
ylim([0.1, 1.2])


% Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_IntraDynamics_MSC.pdf';
% pause(3)
% exportgraphics(fig, fullfile(figure_folder, filename), 'resolution', 600)
% close all





%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONAL SAVING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% if save_results || export_figures
%     if ~isfolder(output_folder), mkdir(output_folder); end
% end
% if save_results
%     save(fullfile(output_folder,'OffshoreTurbines_MotionMSC_AllPairs.mat'), ...
%         'msc_spectra','average_msc','wavelength_msc','combined_msc', ...
%         'msc_qc','pair_catalog','DOFs','DOF_names','pair_names', ...
%         'psd_options','sampling_frequency','forcing_frequencies', ...
%         'turbine_selection','turbine_catalog','farm_arrangements', ...
%         'farm_spacings','wavelengths','wave_steepnesses','harmonic_cutoff', ...
%         'exclude_shortened_windows_from_averages','-v7.3');
% end
% if export_figures
%     names = fieldnames(msc_figures);
%     for k = 1:length(names)
%         exportgraphics(msc_figures.(names{k}),fullfile(output_folder, ...
%             ['OffshoreTurbines_MSC_',names{k},'.pdf']),'ContentType','vector');
%     end
% end
% 
% fprintf('\nMSC calculation complete. Results remain in the workspace.\n')
% fprintf('Main summary: combined_msc.LM5.pitch_kal__yaw_kal.MSC\n')
% fprintf('Individual: msc_spectra.Inline.SX50.LM5_AK12(7).pitch_kal__yaw_kal.MSC\n')

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function out = compute_welch_msc(signal1, signal2, fs, f_wave, options)
% Both DOFs must come from the SAME turbine/time base. Preserve their sample
% alignment using the longest jointly finite run; never remove NaNs separately.
    out = struct('accepted',false,'reason',"",'f',[],'f_norm',[], ...
        'MSC',[],'Pxx',[],'Pyy',[],'Pxy',[],'phase_rad',[], ...
        'n_total',0,'n_used',0,'first_sample',nan,'last_sample',nan, ...
        'requested_window_length',round(options.n_periods*fs/f_wave), ...
        'window_length',nan,'n_overlap',nan,'n_windows',0, ...
        'shortened_window',false,'n_spectra',0,'n_per_frequency',[]);

    if ~isnumeric(signal1) || ~isnumeric(signal2) || ...
            ~isreal(signal1) || ~isreal(signal2) || ...
            isempty(signal1) || isempty(signal2) || ...
            ~isvector(signal1) || ~isvector(signal2)
        out.reason = "Missing or malformed signal"; return
    end
    if numel(signal1) ~= numel(signal2)
        out.reason = "Signal lengths differ; check sample alignment"; return
    end
    x = double(signal1(:)); y = double(signal2(:));
    out.n_total = numel(x);
    edges = diff([false; isfinite(x) & isfinite(y); false]);
    starts = find(edges == 1); stops = find(edges == -1)-1;
    if isempty(starts)
        out.reason = "No jointly finite samples"; return
    end
    [~,longest] = max(stops-starts+1);
    out.first_sample = starts(longest); out.last_sample = stops(longest);
    x = x(out.first_sample:out.last_sample);
    y = y(out.first_sample:out.last_sample);
    N = numel(x); out.n_used = N;

    window_len = out.requested_window_length;
    if window_len > N
        window_len = floor(N/4); % Same fallback as the PSD script.
        out.shortened_window = true;
    end
    out.window_length = window_len;
    if window_len < 4
        out.reason = "Too few common samples"; return
    end
    n_overlap = round(options.overlap*window_len);
    out.n_overlap = n_overlap;
    out.n_windows = 1 + floor((N-window_len)/(window_len-n_overlap));
    if out.n_windows < options.min_windows
        out.reason = "Fewer than two Welch windows"; return
    end

    norm_x = norm(x); norm_y = norm(y);
    switch options.detrend
        case 'linear'
            x = detrend(x,'linear'); y = detrend(y,'linear');
        case 'constant'
            x = detrend(x,'constant'); y = detrend(y,'constant');
        case 'none'
            % Retain the original signals.
        otherwise
            error('Unknown detrending option: %s',options.detrend)
    end
    if norm(x) <= 100*eps*max(norm_x,realmin) || ...
            norm(y) <= 100*eps*max(norm_y,realmin)
        out.reason = "Zero or numerically negligible detrended signal"; return
    end

    window = hamming(window_len);
    [Cxy,f] = mscohere(x,y,window,n_overlap,[],fs);
    [Pxx,~] = pwelch(x,window,n_overlap,[],fs);
    [Pyy,~] = pwelch(y,window,n_overlap,[],fs);
    [Pxy,~] = cpsd(x,y,window,n_overlap,[],fs);
    good = isfinite(Cxy) & isfinite(Pxx) & isfinite(Pyy) & Pxx>0 & Pyy>0;
    Cxy(~good) = nan;
    if ~any(good)
        out.reason = "No defined coherence bins"; return
    end
    out.accepted = true; out.reason = "Accepted";
    out.f = f; out.f_norm = f/f_wave;
    out.MSC = min(1,max(0,Cxy)); % Limit numerical roundoff only.
    out.MSC(~good) = nan;       % Preserve undefined bins explicitly.
    out.Pxx = Pxx; out.Pyy = Pyy; out.Pxy = Pxy;
    out.phase_rad = angle(Pxy); out.phase_rad(~good) = nan;
    out.n_spectra = 1; out.n_per_frequency = double(good);
end

function out = average_msc_items(items,f_wave)
% Equal weight per item at this averaging level. Choose the finest available
% native grid within the wavelength. Linear interpolation never extrapolates.
    lengths = cellfun(@(r)numel(r.f_norm),items);
    [~,reference] = max(lengths);
    f = items{reference}.f_norm(:);
    C = nan(numel(f),numel(items));
    counts = zeros(size(C));
    n_spectra = 0;
    for k = 1:numel(items)
        r = items{k}; n_spectra = n_spectra + r.n_spectra;
        if isequal(f,r.f_norm(:))
            C(:,k) = r.MSC(:);
            counts(:,k) = r.n_per_frequency(:);
        else
            C(:,k) = interp1(r.f_norm,r.MSC,f,'linear',nan);
            counts(:,k) = interp1(r.f_norm,r.n_per_frequency,f,'nearest',0);
        end
    end
    counts(~isfinite(C)) = 0;
    out.f = f*f_wave; out.f_norm = f;
    out.MSC = mean(C,2,'omitnan');
    out.n_spectra = n_spectra;
    out.n_groups = numel(items);
    out.n_groups_per_frequency = sum(isfinite(C),2);
    out.n_per_frequency = sum(counts,2);
    % Group quantiles describe items entering THIS level, not independent
    % replicates or confidence intervals. Final case_* fields use raw cases.
    out.group_median = row_quantile(C,0.5);
    out.group_p25 = row_quantile(C,0.25);
    out.group_p75 = row_quantile(C,0.75);
end

function q = row_quantile(A,probability)
% Linear interpolation at rank 1+(n-1)*p; no Statistics Toolbox needed.
    q = nan(size(A,1),1);
    for k = 1:size(A,1)
        v = sort(A(k,isfinite(A(k,:))));
        if isempty(v), continue; end
        r = 1+(numel(v)-1)*probability;
        lo = floor(r); hi = ceil(r);
        q(k) = v(lo)+(r-lo)*(v(hi)-v(lo));
    end
end

function fig = plot_msc_summary(data,pairs,labels,waves,wave_values, ...
        colors,fmax,tick_size,label_size,show_spread,ncols)
    nrows = ceil(numel(pairs)/ncols);
    fig = figure('Color','white','Units','centimeters', ...
        'Position',[5,5,max(16,5*ncols),max(5,4.5*nrows)]);
    tile = tiledlayout(nrows,ncols,'TileSpacing','compact','Padding','compact');
    legend_handles = gobjects(1,numel(waves));
    legend_labels = cell(1,numel(waves));
    legend_axis = [];
    for p = 1:numel(pairs)
        ax = nexttile(tile); hold(ax,'on');
        if isempty(legend_axis), legend_axis = ax; end
        for w = 1:numel(waves)
            key = ['LM',num2str(waves(w))];
            if ~isfield(data,key) || ~isfield(data.(key),pairs{p}), continue; end
            r = data.(key).(pairs{p});
            if show_spread
                good = r.f_norm<=fmax & isfinite(r.case_p25) & isfinite(r.case_p75);
                xx = r.f_norm(good); lo = r.case_p25(good); hi = r.case_p75(good);
                fill(ax,[xx;flipud(xx)],[lo;flipud(hi)],colors(w,:), ...
                    'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off');
            end
            plot(ax,r.f_norm,r.MSC,'Color',colors(w,:),'LineWidth',1.5, ...
                'HandleVisibility','off');
            % Keep legend handles on ONE axes, even if some pairs are missing.
            if ~isgraphics(legend_handles(w))
                legend_handles(w) = plot(legend_axis,nan,nan, ...
                    'Color',colors(w,:),'LineWidth',1.5);
                legend_labels{w} = sprintf('$\\lambda/D = %g$',wave_values.(key));
            end
        end
        format_msc_axis(ax,labels{p},fmax,tick_size);
    end
    xlabel(tile,'$f/f_{wave}$','Interpreter','latex','FontSize',label_size)
    ylabel(tile,'Mean magnitude-squared coherence','FontSize',label_size)
    good = isgraphics(legend_handles);
    if any(good)
        leg = legend(legend_axis,legend_handles(good),legend_labels(good), ...
            'Interpreter','latex','Orientation','horizontal', ...
            'FontSize',tick_size,'Box','off');
        leg.Layout.Tile = 'north';
    end
end

function format_msc_axis(ax,label,fmax,tick_size)
    xline(ax,[1,2],'-','Color',[0.65,0.65,0.65],'HandleVisibility','off');
    xline(ax,[0.5,1.5],'--','Color',[0.8,0.8,0.8],'HandleVisibility','off');
    xlim(ax,[0,fmax]); ylim(ax,[0,1]);
    xticks(ax,0:0.5:fmax); yticks(ax,0:0.25:1);
    set(ax,'FontSize',tick_size,'TickLabelInterpreter','latex','Box','on');
    title(ax,label,'FontSize',tick_size,'Interpreter','none');
end

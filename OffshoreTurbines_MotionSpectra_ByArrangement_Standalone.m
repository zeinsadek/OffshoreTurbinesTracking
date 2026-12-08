%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OFFSHORE TURBINES: AVERAGE MOTION POWER SPECTRA
% STANDALONE: LOAD TRACKING, COMPUTE PSD, AVERAGE, AND PLOT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All available turbines are included; Inline and Staggered remain separate.
% Two main figures: arrangement-separated PSDs and paired power ratios.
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

% Use 'turbines' for every turbine; use 'centers' for center turbines only.
turbine_selection = 'turbines';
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
psd_options.n_periods = 24;
psd_options.overlap = 0.5;
psd_options.detrend = 'linear';

labelFontSize = 10;
tickFontSize = 8;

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
% FIGURE 1: SPECTRA, INLINE SOLID / STAGGERED DASHED
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This section can also run after the original script has computed
% average_spectra. It rebuilds wavelength_spectra without combining layouts.
% Within each steepness: equal weight per available turbine/spacing PSD.
% Across steepnesses: equal weight per available steepness, as before.

tickFontSize = 8;
labelFontSize = 10;
line_width = 1.1;

layouts = {'Inline','Staggered'};
line_styles = {'-',':'};
wavelength_keys = {'LM2','LM3','LM4','LM5'};
wavelength_values = [2,3,4,5];

colors = [255,190,11;
          251,86,7;
          255,0,110;
          131,56,236]/255;

frequency_limit = 2.25;
band_half_width = 0.10;
harmonic_centers = 1:floor(frequency_limit);
subharmonic_centers = 0.5:1:frequency_limit;

translation_limits = [1E-10,1E-2];
rotation_limits = [1E-4,1E3];
show_integration_bands = true;
band_alpha = 0.10;
harmonic_band_color = [43,45,66]/255;
subharmonic_band_color = [141,153,174]/255;

save_figures = true;
figure_folder = fullfile(offshore_path, ...
    'Publishing','PowerMotion','Tracking','Results');
spectra_filename = 'Offshore_PowerMotion_Tracking_Spectra_ByArrangement.pdf';
ratio_filename = 'Offshore_PowerMotion_Tracking_HarmonicVsSubharmonic_ByArrangement.pdf';

% Average steepnesses separately for each arrangement and wavelength.
wavelength_spectra = struct;
for a = 1:numel(layouts)
    arrangement = layouts{a};
    for w = 1:numel(wavelength_keys)
        wavelength_name = wavelength_keys{w};
        for d = 1:numel(DOFs)
            DOF = DOFs{d};
            PSD_tmp = [];
            average_frequency = [];

            for st = 1:numel(wave_steepnesses)
                wave = sprintf('%s_AK%02d', wavelength_name, ...
                    round(100*wave_steepnesses(st)));
                if ~isfield(average_spectra, arrangement) || ...
                        ~isfield(average_spectra.(arrangement), wave) || ...
                        ~isfield(average_spectra.(arrangement).(wave), DOF)
                    continue
                end
                R = average_spectra.(arrangement).(wave).(DOF);
                frequency = R.f_norm(:);
                if isempty(average_frequency)
                    average_frequency = frequency;
                    PSD_tmp = nan(numel(frequency),0);
                end
                if isequal(frequency, average_frequency)
                    PSD_tmp(:,end+1) = R.Pxx(:);
                else
                    PSD_tmp(:,end+1) = interp1(frequency, R.Pxx(:), ...
                        average_frequency, 'linear', nan);
                end
            end

            if isempty(PSD_tmp), continue; end
            R = struct;
            R.f_norm = average_frequency;
            R.Pxx = mean(PSD_tmp,2,'omitnan');
            R.n_steepnesses = size(PSD_tmp,2);
            wavelength_spectra.(arrangement).(wavelength_name).(DOF) = R;
        end
    end
end

fig_spectra = figure('Color','white','Units','centimeters', ...
    'Position',[10,10,16,7.5]);
t_spectra = tiledlayout(2,3,'Padding','tight','TileSpacing','tight');
ax_spectra = gobjects(1,numel(DOFs));

for d = 1:numel(DOFs)
    DOF = DOFs{d};
    ax_spectra(d) = nexttile(t_spectra);
    ax = ax_spectra(d);
    hold(ax,'on')
    set(ax,'YScale','log','FontSize',tickFontSize, ...
        'TickLabelInterpreter','latex');
    xlim(ax,[0,frequency_limit])
    if ismember(DOF,translations)
        ylim(ax,translation_limits)
    else
        ylim(ax,rotation_limits)
    end

    % Bands are drawn first, behind the spectra, with matching ratio limits.
    if show_integration_bands
        peak_groups = {harmonic_centers,subharmonic_centers};
        band_colors = {harmonic_band_color,subharmonic_band_color};
        yl = ylim(ax);
        for g = 1:2
            for center = peak_groups{g}
                x1 = max(0,center-band_half_width);
                x2 = min(frequency_limit,center+band_half_width);
                patch(ax,[x1,x2,x2,x1], ...
                    [yl(1),yl(1),yl(2),yl(2)],band_colors{g}, ...
                    'FaceAlpha',band_alpha,'EdgeColor','none', ...
                    'HandleVisibility','off');
            end
        end
    end

    xline(ax,harmonic_centers,'-','Color',[0.6,0.6,0.6], ...
        'LineWidth',0.5,'HandleVisibility','off');
    xline(ax,subharmonic_centers,'--','Color',[0.6,0.6,0.6], ...
        'LineWidth',0.5,'HandleVisibility','off');

    for a = 1:numel(layouts)
        arrangement = layouts{a};
        for w = 1:numel(wavelength_keys)
            wavelength_name = wavelength_keys{w};
            if ~isfield(wavelength_spectra,arrangement) || ...
                    ~isfield(wavelength_spectra.(arrangement),wavelength_name) || ...
                    ~isfield(wavelength_spectra.(arrangement).(wavelength_name),DOF)
                continue
            end
            R = wavelength_spectra.(arrangement).(wavelength_name).(DOF);
            plot_power = R.Pxx;
            plot_power(plot_power <= 0) = nan;
            plot(ax,R.f_norm,plot_power,'Color',colors(w,:), ...
                'LineStyle',line_styles{a},'LineWidth',line_width, ...
                'HandleVisibility','off');
        end
    end

    text(ax,0.04,0.07,DOF_names.(DOF),'Units','normalized', ...
        'Interpreter','latex','FontSize',tickFontSize);
    if d <= 3, ax.XTickLabel = []; end
    if ~ismember(d,[1,4]), ax.YTickLabel = []; end
    box(ax,'on')
end

ylabel(ax_spectra(1),'PSD [m$^2$/Hz]', ...
    'Interpreter','latex','FontSize',labelFontSize)
% Keep the rotation units used in your original script; verify against data.
ylabel(ax_spectra(4),'PSD [rad$^2$/Hz]', ...
    'Interpreter','latex','FontSize',labelFontSize)
xlabel(t_spectra,'$f \mathbin{/} f_{wave}$', ...
    'Interpreter','latex','FontSize',labelFontSize)
linkaxes(ax_spectra,'x')
linkaxes(ax_spectra(1:3),'y')
linkaxes(ax_spectra(4:6),'y')

% Separate legend keys for wavelength color and arrangement line style.
legend_handles = gobjects(1,numel(wavelength_keys)+numel(layouts));
for w = 1:numel(wavelength_keys)
    legend_handles(w) = plot(ax_spectra(1),nan,nan, ...
        'Color',colors(w,:),'LineWidth',2, ...
        'DisplayName',sprintf('$\\lambda = %gD$',wavelength_values(w)));
end
for a = 1:numel(layouts)
    legend_handles(numel(wavelength_keys)+a) = plot(ax_spectra(1),nan,nan, ...
        'Color','k','LineStyle',line_styles{a},'LineWidth',2, ...
        'DisplayName',layouts{a});
end
leg_spectra = legend(ax_spectra(1),legend_handles, ...
    'Interpreter','latex','Orientation','horizontal', ...
    'NumColumns',6,'FontSize',tickFontSize,'Box','off');
leg_spectra.Layout.Tile = 'north';
leg_spectra.AutoUpdate = 'off';
leg_spectra.IconColumnWidth = 15;

% if save_figures
%     if ~isfolder(figure_folder), mkdir(figure_folder); end
%     drawnow
%     exportgraphics(fig_spectra,fullfile(figure_folder,spectra_filename), ...
%         'ContentType','vector','BackgroundColor','white');
% end


% Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_FullyAveragedSpectra.pdf';
% pause(3)
% exportgraphics(fig_spectra, fullfile(figure_folder, filename), 'resolution', 600)
% close all




%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE 2: HARMONIC / SUBHARMONIC RATIO, PAIRED BY WAVELENGTH
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Eight bars per DOF, in this order:
% LM2 Inline, LM2 Staggered, LM3 Inline, LM3 Staggered, ...
% Ratios are calculated from each arrangement's averaged PSD, as before.
% They are not averages of individual turbine ratios.

inline_alpha = 1;
staggered_alpha = 0.30;       % Smaller = lighter Staggered bars
bar_width = 0.90;
ratio_limits = [1E-3,1E3];

% Dimensions: DOF x wavelength x arrangement.
harmonic_power = nan(numel(DOFs),numel(wavelength_keys),numel(layouts));
subharmonic_power = nan(size(harmonic_power));
power_ratio = nan(size(harmonic_power));

for a = 1:numel(layouts)
    arrangement = layouts{a};
    for d = 1:numel(DOFs)
        DOF = DOFs{d};
        for w = 1:numel(wavelength_keys)
            wavelength_name = wavelength_keys{w};
            if ~isfield(wavelength_spectra,arrangement) || ...
                    ~isfield(wavelength_spectra.(arrangement),wavelength_name) || ...
                    ~isfield(wavelength_spectra.(arrangement).(wavelength_name),DOF)
                continue
            end
            R = wavelength_spectra.(arrangement).(wavelength_name).(DOF);
            frequency = R.f_norm(:);
            power_spectra = R.Pxx(:);
            wave_frequency = forcing_frequencies.(wavelength_name);

            peak_groups = {harmonic_centers,subharmonic_centers};
            integrated_power = nan(1,2);
            for g = 1:2
                peak_centers = peak_groups{g};
                band_power = nan(size(peak_centers));
                for p = 1:numel(peak_centers)
                    lower_frequency = max(0,peak_centers(p)-band_half_width);
                    upper_frequency = min(frequency_limit, ...
                        peak_centers(p)+band_half_width);
                    if frequency(1) > lower_frequency || ...
                            frequency(end) < upper_frequency
                        continue
                    end
                    selection = frequency > lower_frequency & ...
                        frequency < upper_frequency;
                    band_frequency = [lower_frequency; ...
                        frequency(selection);upper_frequency];
                    band_PSD = interp1(frequency,power_spectra, ...
                        band_frequency,'linear',nan);
                    if any(~isfinite(band_PSD)), continue; end
                    % Convert normalized frequency to Hz for band variance.
                    % This factor cancels in the harmonic/subharmonic ratio.
                    band_power(p) = trapz(band_frequency*wave_frequency,band_PSD);
                end
                if all(isfinite(band_power))
                    integrated_power(g) = sum(band_power);
                end
            end

            harmonic_power(d,w,a) = integrated_power(1);
            subharmonic_power(d,w,a) = integrated_power(2);
            if all(isfinite(integrated_power)) && integrated_power(2) > 0
                power_ratio(d,w,a) = integrated_power(1)/integrated_power(2);
            end
        end
    end
end

% Interleave arrangements within each wavelength, rather than grouping
% all Inline wavelengths before all Staggered wavelengths.
bar_values = nan(numel(DOFs),2*numel(wavelength_keys));
for w = 1:numel(wavelength_keys)
    bar_values(:,2*w-1) = power_ratio(:,w,1);
    bar_values(:,2*w) = power_ratio(:,w,2);
end
% Zero ratios have no finite location on a logarithmic axis.
bar_values(bar_values <= 0) = nan;

fig_ratio = figure('Color','white','Units','centimeters', ...
    'Position',[10,10,16,4]);
t_ratio = tiledlayout(1,1,'Padding','tight','TileSpacing','tight');
ax_ratio = nexttile(t_ratio);
hold(ax_ratio,'on')
b = bar(ax_ratio,1:numel(DOFs),bar_values,'grouped', ...
    'BarWidth',bar_width,'BaseValue',ratio_limits(1), ...
    'HandleVisibility','off');

for w = 1:numel(wavelength_keys)
    b(2*w-1).FaceColor = colors(w,:);
    b(2*w-1).FaceAlpha = inline_alpha;
    b(2*w-1).EdgeColor = 'none';
    b(2*w).FaceColor = colors(w,:);
    b(2*w).FaceAlpha = staggered_alpha;
    b(2*w).EdgeColor = 'none';
end

yline(ax_ratio,1,'--k','LineWidth',1.1,'HandleVisibility','off');
motion_labels = cellfun(@(DOF) DOF_names.(DOF), ...
    DOFs,'UniformOutput',false);
set(ax_ratio,'YScale','log','XTick',1:numel(DOFs), ...
    'XTickLabel',motion_labels,'TickLabelInterpreter','latex', ...
    'FontSize',tickFontSize);
ylim(ax_ratio,ratio_limits)
xlim(ax_ratio,[0.5,numel(DOFs)+0.5])
ylabel(ax_ratio,'$P_{\mathrm{h}} \mathbin{/} P_{\mathrm{sh}}$', ...
    'Interpreter','latex','FontSize',labelFontSize)
box(ax_ratio,'on')
grid(ax_ratio,'on')
ax_ratio.Layer = 'top';

legend_handles = gobjects(1,numel(wavelength_keys)+numel(layouts));
for w = 1:numel(wavelength_keys)
    legend_handles(w) = patch(ax_ratio,nan,nan,colors(w,:), ...
        'EdgeColor','none', ...
        'DisplayName',sprintf('$\\lambda = %gD$',wavelength_values(w)));
end
legend_handles(5) = patch(ax_ratio,nan,nan,[0.3,0.3,0.3], ...
    'FaceAlpha',inline_alpha,'EdgeColor','none','DisplayName','Inline');
legend_handles(6) = patch(ax_ratio,nan,nan,[0.3,0.3,0.3], ...
    'FaceAlpha',staggered_alpha,'EdgeColor','none','DisplayName','Staggered');
leg_ratio = legend(ax_ratio,legend_handles,'Interpreter','latex', ...
    'Orientation','horizontal','NumColumns',6, ...
    'FontSize',tickFontSize,'Box','off', 'location', 'north');
% leg_ratio.Layout.Tile = 'north';
leg_ratio.AutoUpdate = 'off';
leg_ratio.IconColumnWidth = 15;

% if save_figures
%     if ~isfolder(figure_folder), mkdir(figure_folder); end
%     drawnow
%     exportgraphics(fig_ratio,fullfile(figure_folder,ratio_filename), ...
%         'ContentType','vector','BackgroundColor','white');
% end

% Figures remain open. Each section can be edited and rerun separately.
% power_ratio(:,:,1) = Inline; power_ratio(:,:,2) = Staggered.

% % Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_HarmonicVsSubharmonic.pdf';
% pause(3)
% exportgraphics(fig_ratio, fullfile(figure_folder, filename), 'resolution', 600)
% close all




%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTION: WELCH POWER SPECTRAL DENSITY
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function psd_out = compute_welch_psd(signal, fs, f_wave, options)
% Original Welch method; retain the longest continuous finite segment.
    psd_out = [];
    if ~isnumeric(signal) || ~isreal(signal) || ...
            ~isvector(signal) || isempty(signal)
        return
    end
    signal = double(signal(:));
    valid = isfinite(signal);
    edges = diff([false;valid;false]);
    starts = find(edges == 1);
    stops = find(edges == -1)-1;
    if isempty(starts), return; end
    [~,longest] = max(stops-starts+1);
    signal = signal(starts(longest):stops(longest));
    N = length(signal);
    if N < 4, return; end
    switch options.detrend
        case 'linear'
            signal = detrend(signal,'linear');
        case 'constant'
            signal = detrend(signal,'constant');
        case 'none'
            % Keep the original signal.
    end
    window_len = round(options.n_periods*fs/f_wave);
    if window_len > N, window_len = floor(N/4); end
    if window_len < 4, return; end
    n_overlap = round(options.overlap*window_len);
    [Pxx,f] = pwelch(signal,hamming(window_len),n_overlap,[],fs);
    psd_out.f = f;
    psd_out.f_norm = f/f_wave;
    psd_out.Pxx = Pxx;
end


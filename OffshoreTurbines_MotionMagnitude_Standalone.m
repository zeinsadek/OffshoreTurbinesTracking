%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MOTION MAGNITUDE: WAVE AMPLITUDE AND WAVELENGTH
% Standalone: load tracking, compute per-turbine STD, average, plot.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Average individual STDs within each spacing, then average spacing means.
% This is the arithmetic mean turbine STD, not sqrt(mean(variance)) and
% not the STD of a farm-averaged time signal. No linear detrending is used.
% STD uses N-1 normalization; demeaned RMS differs by sqrt((N-1)/N).
% Uses the existing filtered tracking signals; no further outlier screen.
% Translations are stored in metres; rotations are stored in degrees.
% Nominal wave amplitude: a/D = (ak)*(lambda/D)/(2*pi), NOT wave height H/D.
% Requires only base MATLAB. No custom functions or colormaps are needed.
%
% Outputs left in workspace:
%   motion_turbines: each accepted turbine's STD and finite sample count
%   motion_cases:    turbine-mean STD within each spacing; Used flag
%   motion_summary:  mean across spacings, counts, and spacing-to-spacing SD
%   motion_figures / motion_axes: handles for manual editing

clear; close all; clc;

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% IMPORT TRACKING -- SAME PREAMBLE AS THE SPECTRA SCRIPT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

offshore_path = "/Users/zeinsadek/Desktop/Experiments/Offshore";
tracking_path = fullfile(offshore_path, "Tracking/Data/Matfiles");
harmonic_cutoff = 5;
tracking_file = fullfile(tracking_path, 'AllData', sprintf( ...
    'OffshoreTracking_AllDataCombined_SavitskyGolay_Cutoff_%1.0f.mat', ...
    harmonic_cutoff));

assert(isfile(tracking_file), 'Tracking file not found: %s', tracking_file);
fprintf('Loading tracking data...\n')
loaded = load(tracking_file, 'tracking');
assert(isfield(loaded, 'tracking'), 'MAT-file must contain tracking.');
full_tracking = loaded.tracking;
clear loaded

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SELECTION AND STYLE -- EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

farm_arrangements = {'Inline','Staggered'};
farm_spacings = [5,4.5,4,3.5];
wavelength_keys = {'LM2','LM3','LM4','LM5'};
wave_steepnesses = [0.06,0.09,0.12];
wavelength_map = struct('LM2',2,'LM3',3,'LM4',4,'LM5',5, ...
    'LM25',2.5,'LM33',5/1.5);

% 'turbines': all turbines; 'centers': previous center-turbine selection.
turbine_selection = 'turbines';
turbine_catalog.Inline.turbines = 1:12;
turbine_catalog.Staggered.turbines = 1:10;
turbine_catalog.Inline.centers = [2,5,8,10];
turbine_catalog.Staggered.centers = [2,4,7,9];

% 'common': same available spacings for every selected wave condition,
%           separately for each arrangement and DOF (default).
% 'available': use all available spacings at each wave condition.
% Adding SX50-only LM25/LM33 under 'common' restricts ALL waves to SX50.
spacing_mode = 'common';
minimum_samples = 3;

% IMPORTANT: tracking y is vertical, so y_kal = Heave and z_kal = Sway.
% Display translations on the first row and rotations on the second row.
DOFs = {'x_kal','z_kal','y_kal','roll_kal','pitch_kal','yaw_kal'};
motion_names = {'Surge','Sway','Heave','Roll','Pitch','Yaw'};
motion_symbols = {'x','z','y','\phi','\theta','\psi'};
display_scale = [1000,1000,1000,1,1,1]; % metres -> mm; degrees unchanged
display_units = {'mm','mm','mm','deg','deg','deg'};

show_spacing_points = true; % Faint points = means within individual spacings.
show_no_wave = true;        % Horizontal references, never lambda/D = 0.
no_wave_key = 'LM0_AK00';
show_spacing_errorbars = false; % +/- 1 SD across spacing MEANS; NOT a CI.

tickFontSize = 8;
labelFontSize = 10;
legendFontSize = 7;
figure_width_cm = 18;
figure_height_cm = 11;
line_width = 1.1;
marker_size = 5;
spacing_marker_area = 10;
spacing_alpha = 0.20;
layout_markers = {'o','s'};
layout_styles = {'-','--'};
baseline_colors = [0.25,0.25,0.25;0.60,0.60,0.60];

% Same wavelength colors as the recent power figures.
wavelength_colors = struct('LM5',[131,56,236]/255, ...
    'LM4',[255,0,110]/255,'LM3',[251,86,7]/255, ...
    'LM2',[255,190,11]/255,'LM25',[0.10,0.65,0.55], ...
    'LM33',[0.10,0.45,0.85]);
steepness_colors = [0.00,0.45,0.70;0.90,0.60,0.00;0.80,0.20,0.40];

assert(ismember(spacing_mode, {'common','available'}));
assert(ismember(turbine_selection, {'turbines','centers'}));
assert(all(isfield(wavelength_map,wavelength_keys)));
assert(all(isfield(wavelength_colors,wavelength_keys)));
assert(numel(wave_steepnesses) <= size(steepness_colors,1));

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COMPUTE EACH TURBINE'S STD AND EACH SPACING'S MEAN STD
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

wave_keys = cell(1,numel(wavelength_keys)*numel(wave_steepnesses));
wave_lambda = nan(size(wave_keys));
wave_ak = nan(size(wave_keys));
c = 0;
for w = 1:numel(wavelength_keys)
    for st = 1:numel(wave_steepnesses)
        c = c+1;
        wave_keys{c} = sprintf('%s_AK%02d',wavelength_keys{w}, ...
            round(100*wave_steepnesses(st)));
        wave_lambda(c) = wavelength_map.(wavelength_keys{w});
        wave_ak(c) = wave_steepnesses(st);
    end
end
% The baseline is collected separately from the wave-selection intersection.
collect_keys = [wave_keys,{no_wave_key}];
collect_lambda = [wave_lambda,NaN];
collect_ak = [wave_ak,0];
turbine_records = cell(0,12);
case_records = cell(0,11);

fprintf('Computing individual turbine STDs...\n')
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking,arrangement), continue; end
    turbines = turbine_catalog.(arrangement).(turbine_selection);
    for s = 1:numel(farm_spacings)
        spacing = sprintf('SX%02d',round(10*farm_spacings(s)));
        if ~isfield(full_tracking.(arrangement),spacing), continue; end
        for w = 1:numel(collect_keys)
            wave = collect_keys{w};
            if ~isfield(full_tracking.(arrangement).(spacing),wave), continue; end
            tracks = full_tracking.(arrangement).(spacing).(wave);
            lambda_D = collect_lambda(w);
            ak = collect_ak(w);
            is_no_wave = strcmp(wave,no_wave_key);
            amplitude_D = ak*lambda_D/(2*pi);
            if is_no_wave, amplitude_D = 0; end
            for d = 1:numel(DOFs)
                values = [];
                for t = turbines
                    if t > numel(tracks) || ~isfield(tracks(t),DOFs{d})
                        continue
                    end
                    signal = tracks(t).(DOFs{d});
                    if ~isnumeric(signal) || ~isreal(signal) || ~isvector(signal)
                        continue
                    end
                    signal = double(signal(:));
                    signal = signal(isfinite(signal));
                    if numel(signal) < minimum_samples, continue; end
                    value = std(signal,0)*display_scale(d);
                    values(end+1) = value; %#ok<SAGROW>
                    turbine_records(end+1,:) = {arrangement,farm_spacings(s), ...
                        wave,lambda_D,ak,amplitude_D,DOFs{d}, ...
                        motion_names{d},t,numel(signal),value,is_no_wave}; %#ok<SAGROW>
                end
                if isempty(values), continue; end
                case_records(end+1,:) = {arrangement,farm_spacings(s), ...
                    wave,lambda_D,ak,amplitude_D,DOFs{d},motion_names{d}, ...
                    mean(values),numel(values),is_no_wave}; %#ok<SAGROW>
            end
        end
    end
end
assert(~isempty(case_records), 'No valid tracking signals found.');
motion_turbines = cell2table(turbine_records,'VariableNames', ...
    {'Arrangement','Spacing','WaveKey','Wavelength','Steepness','Amplitude_D', ...
    'DOF','Motion','Turbine','NSamples','STD','IsNoWave'});
motion_cases = cell2table(case_records,'VariableNames', ...
    {'Arrangement','Spacing','WaveKey','Wavelength','Steepness','Amplitude_D', ...
    'DOF','Motion','MeanSTD','NTurbines','IsNoWave'});
motion_cases.Used = false(height(motion_cases),1);
clear full_tracking tracks signal turbine_records case_records

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% AVERAGE SPACING MEANS WITH EQUAL WEIGHT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

summary_records = cell(0,14);
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    for d = 1:numel(DOFs)
        base = strcmp(motion_cases.Arrangement,arrangement) & ...
            strcmp(motion_cases.DOF,DOFs{d});
        selected_spacings = farm_spacings;
        if strcmp(spacing_mode,'common')
            for w = 1:numel(wave_keys)
                idx = base & strcmp(motion_cases.WaveKey,wave_keys{w});
                selected_spacings = intersect(selected_spacings, ...
                    motion_cases.Spacing(idx),'stable');
            end
        end
        if isempty(selected_spacings)
            warning('No common spacings for %s / %s. Check selected waves.', ...
                arrangement,motion_names{d});
            continue
        end
        for w = 1:numel(collect_keys)
            idx = base & strcmp(motion_cases.WaveKey,collect_keys{w}) & ...
                ismember(motion_cases.Spacing,selected_spacings);
            if ~any(idx), continue; end
            motion_cases.Used(idx) = true;
            C = motion_cases(idx,:);
            spacing_sd = NaN;
            if height(C)>1, spacing_sd = std(C.MeanSTD,0); end
            summary_records(end+1,:) = {arrangement,DOFs{d},motion_names{d}, ...
                collect_keys{w},collect_lambda(w),collect_ak(w),C.Amplitude_D(1), ...
                C.IsNoWave(1),mean(C.MeanSTD),spacing_sd,height(C), ...
                sum(C.NTurbines),strjoin(compose('%.1f',C.Spacing),', '), ...
                display_units{d}}; %#ok<SAGROW>
        end
    end
end
assert(~isempty(summary_records),'No summaries found. Try spacing_mode = available.');
motion_summary = cell2table(summary_records,'VariableNames', ...
    {'Arrangement','DOF','Motion','WaveKey','Wavelength','Steepness', ...
    'Amplitude_D','IsNoWave','MeanSTD','SDSpacingMeans','NSpacings', ...
    'NTurbineRecords','SpacingsUsed','Units'});
clear summary_records
disp(motion_summary(:,{'Arrangement','Motion','WaveKey','MeanSTD', ...
    'NSpacings','NTurbineRecords','SpacingsUsed','Units'}))
% NTurbineRecords counts turbine/case observations, not independent repeats.
% In common mode each layout/DOF uses the same spacings across wave cases.
% Missing turbine signals can still change turbine composition; inspect
% motion_turbines / motion_cases.NTurbines when interpreting the spread.

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE 1: STD AGAINST NOMINAL WAVE AMPLITUDE a/D
% Color = wavelength; marker = arrangement; no fitted/connecting lines.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

motion_figures.amplitude = figure('Color','white','Units','centimeters', ...
    'Position',[5,5,figure_width_cm,figure_height_cm], ...
    'Name','Motion magnitude against wave amplitude');
ta = tiledlayout(2,3,'Padding','compact','TileSpacing','compact');
motion_axes.amplitude = gobjects(1,6);

for d = 1:numel(DOFs)
    ax = nexttile(ta); motion_axes.amplitude(d) = ax; hold(ax,'on')
    for a = 1:numel(farm_arrangements)
        for w = 1:numel(wavelength_keys)
            color = wavelength_colors.(wavelength_keys{w});
            idx = strcmp(motion_summary.Arrangement,farm_arrangements{a}) & ...
                strcmp(motion_summary.DOF,DOFs{d}) & ...
                motion_summary.Wavelength == wavelength_map.(wavelength_keys{w}) & ...
                ~motion_summary.IsNoWave;
            C = motion_summary(idx,:);
            if show_spacing_points
                j = motion_cases.Used & ...
                    strcmp(motion_cases.Arrangement,farm_arrangements{a}) & ...
                    strcmp(motion_cases.DOF,DOFs{d}) & ...
                    motion_cases.Wavelength == wavelength_map.(wavelength_keys{w}) & ...
                    ~motion_cases.IsNoWave;
                scatter(ax,motion_cases.Amplitude_D(j),motion_cases.MeanSTD(j), ...
                    spacing_marker_area,color,layout_markers{a},'filled', ...
                    'MarkerFaceAlpha',spacing_alpha,'MarkerEdgeAlpha',spacing_alpha, ...
                    'HandleVisibility','off');
            end
            if show_spacing_errorbars
                errorbar(ax,C.Amplitude_D,C.MeanSTD,C.SDSpacingMeans, ...
                    'LineStyle','none','Color',color,'CapSize',3, ...
                    'HandleVisibility','off');
            end
            plot(ax,C.Amplitude_D,C.MeanSTD,'LineStyle','none', ...
                'Marker',layout_markers{a},'MarkerSize',marker_size, ...
                'Color',color,'MarkerFaceColor',color,'HandleVisibility','off');
        end
    end
    add_baselines(ax,motion_summary,DOFs{d},farm_arrangements, ...
        show_no_wave,baseline_colors,layout_styles);
    format_motion_axis(ax,d,motion_names,motion_symbols,display_units, ...
        tickFontSize,labelFontSize);
    xlim(ax,[0,1.08*max(motion_summary.Amplitude_D)])
    if d == 1
        for w = 1:numel(wavelength_keys)
            plot(ax,NaN,NaN,'-','Color',wavelength_colors.(wavelength_keys{w}), ...
                'LineWidth',line_width,'DisplayName',sprintf('$\\lambda/D = %g$', ...
                wavelength_map.(wavelength_keys{w})));
        end
        for a = 1:numel(farm_arrangements)
            plot(ax,NaN,NaN,layout_markers{a},'Color','k','MarkerFaceColor','k', ...
                'LineStyle','none','DisplayName',farm_arrangements{a});
        end
        lg = legend(ax,'Interpreter','latex','Box','off', ...
            'FontSize',legendFontSize,'NumColumns',3);
        lg.Layout.Tile = 'north';
    end
end
xlabel(ta,'Nominal wave amplitude, $a/D$','Interpreter','latex', ...
    'FontSize',labelFontSize);

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIGURE 2: STD AGAINST WAVELENGTH lambda/D
% Color = steepness; solid/circle = inline; dashed/square = staggered.
% Connecting lines are visual guides between discrete measured conditions.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

motion_figures.wavelength = figure('Color','white','Units','centimeters', ...
    'Position',[7,7,figure_width_cm,figure_height_cm], ...
    'Name','Motion magnitude against wavelength');
tw = tiledlayout(2,3,'Padding','compact','TileSpacing','compact');
motion_axes.wavelength = gobjects(1,6);

for d = 1:numel(DOFs)
    ax = nexttile(tw); motion_axes.wavelength(d) = ax; hold(ax,'on')
    for a = 1:numel(farm_arrangements)
        for st = 1:numel(wave_steepnesses)
            color = steepness_colors(st,:);
            % Keep missing wave groups as NaN to break connecting lines.
            x = cellfun(@(k) wavelength_map.(k),wavelength_keys);
            y = nan(size(x)); e = nan(size(x));
            for w = 1:numel(wavelength_keys)
                idx = strcmp(motion_summary.Arrangement,farm_arrangements{a}) & ...
                    strcmp(motion_summary.DOF,DOFs{d}) & ...
                    motion_summary.Wavelength == x(w) & ...
                    abs(motion_summary.Steepness-wave_steepnesses(st))<1e-10 & ...
                    ~motion_summary.IsNoWave;
                if any(idx)
                    y(w) = motion_summary.MeanSTD(idx);
                    e(w) = motion_summary.SDSpacingMeans(idx);
                end
            end
            if show_spacing_points
                j = motion_cases.Used & ...
                    strcmp(motion_cases.Arrangement,farm_arrangements{a}) & ...
                    strcmp(motion_cases.DOF,DOFs{d}) & ...
                    abs(motion_cases.Steepness-wave_steepnesses(st))<1e-10 & ...
                    ~motion_cases.IsNoWave;
                scatter(ax,motion_cases.Wavelength(j),motion_cases.MeanSTD(j), ...
                    spacing_marker_area,color,layout_markers{a},'filled', ...
                    'MarkerFaceAlpha',spacing_alpha,'MarkerEdgeAlpha',spacing_alpha, ...
                    'HandleVisibility','off');
            end
            [x,order] = sort(x); y = y(order); e = e(order);
            if show_spacing_errorbars
                errorbar(ax,x,y,e,'LineStyle','none','Color',color, ...
                    'CapSize',3,'HandleVisibility','off');
            end
            plot(ax,x,y,'Color',color,'LineStyle',layout_styles{a}, ...
                'Marker',layout_markers{a},'MarkerFaceColor',color, ...
                'MarkerSize',marker_size,'LineWidth',line_width, ...
                'HandleVisibility','off');
        end
    end
    add_baselines(ax,motion_summary,DOFs{d},farm_arrangements, ...
        show_no_wave,baseline_colors,layout_styles);
    format_motion_axis(ax,d,motion_names,motion_symbols,display_units, ...
        tickFontSize,labelFontSize);
    set(ax,'XTick',sort(cellfun(@(k) wavelength_map.(k),wavelength_keys)))
    xlim(ax,[min(x)-0.2,max(x)+0.2])
    % Identical y limits make the two horizontal-axis choices comparable.
    limits = [ylim(motion_axes.amplitude(d));ylim(ax)];
    shared_limits = [min(limits(:,1)),max(limits(:,2))];
    ylim(ax,shared_limits); ylim(motion_axes.amplitude(d),shared_limits);
    if d == 1
        for st = 1:numel(wave_steepnesses)
            plot(ax,NaN,NaN,'-','Color',steepness_colors(st,:), ...
                'LineWidth',line_width,'DisplayName', ...
                sprintf('$ak = %.2f$',wave_steepnesses(st)));
        end
        for a = 1:numel(farm_arrangements)
            plot(ax,NaN,NaN,'Color','k','LineStyle',layout_styles{a}, ...
                'Marker',layout_markers{a},'MarkerFaceColor','k', ...
                'DisplayName',farm_arrangements{a});
        end
        lg = legend(ax,'Interpreter','latex','Box','off', ...
            'FontSize',legendFontSize,'NumColumns',3);
        lg.Layout.Tile = 'north';
    end
end
xlabel(tw,'Wavelength, $\lambda/D$','Interpreter','latex', ...
    'FontSize',labelFontSize);

fprintf('\nCreated both figures. Bold markers = equally weighted spacing means.\n')
fprintf('Faint markers = individual spacing means; horizontal lines = no-wave.\n')
fprintf('No-wave: dark solid = Inline; light dashed = Staggered.\n')







%% Plotting my style
% MOTION STD AGAINST WAVE AMPLITUDE

tickFontSize = 8;
labelFontSize = 10;
marker_size = 4;

show_spacing_points = true;
show_no_wave = true;

% Colors follow wavelength_keys: LM2, LM3, LM4, LM5
colors = [255,190,11;
          251,86,7;
          255,0,110;
          131,56,236]/255;

markers = {'o','s'};             % Inline / Staggered
baseline_styles = {'-','--'};
baseline_colors = [0.3,0.3,0.3;
                   0.6,0.6,0.6];


clc; close all
fig_amp = figure('Color','white','Units','centimeters', ...
    'Position',[10,10,16,7.5]);

% Column widths measured in underlying grid tiles
plotCols = 20;
gapCols  = 1;     % Increase for wider gaps

nCols = 3*plotCols + 2*gapCols;

t_amp = tiledlayout(2,nCols, ...
    'Padding','tight','TileSpacing','tight');

ax_amp = gobjects(1,numel(DOFs));

for d = 1:numel(DOFs)

    % Preserve the original order: three plots across each row
    row = floor((d-1)/3) + 1;
    col = mod(d-1,3) + 1;
    
    firstTile = (row-1)*nCols + ...
                (col-1)*(plotCols + gapCols) + 1;
    
    ax_amp(d) = nexttile(t_amp,firstTile,[1,plotCols]);
    hold on

    for a = 1:numel(farm_arrangements)
        for w = 1:numel(wavelength_keys)

            lambda_D = wavelength_map.(wavelength_keys{w});

            % Faint markers: individual spacing means
            idx = motion_cases.Used & ~motion_cases.IsNoWave & ...
                strcmp(motion_cases.Arrangement,farm_arrangements{a}) & ...
                strcmp(motion_cases.DOF,DOFs{d}) & ...
                motion_cases.Wavelength == lambda_D;

            if show_spacing_points
                scatter(motion_cases.Amplitude_D(idx), ...
                    motion_cases.MeanSTD(idx), ...
                    10,colors(w,:),markers{a},'filled', ...
                    'MarkerFaceAlpha',0.2,'MarkerEdgeAlpha',0.2, ...
                    'HandleVisibility','off', ...
                    'HandleVisibility', 'off')
            end

            % Bold markers: average across spacing means
            idx = ~motion_summary.IsNoWave & ...
                strcmp(motion_summary.Arrangement,farm_arrangements{a}) & ...
                strcmp(motion_summary.DOF,DOFs{d}) & ...
                motion_summary.Wavelength == lambda_D;

            if any(idx)
                plot(motion_summary.Amplitude_D(idx), ...
                    motion_summary.MeanSTD(idx), ...
                    'LineStyle',baseline_styles{a},'Marker',markers{a}, ...
                    'linewidth', 1, ...
                    'MarkerSize',marker_size,'Color',colors(w,:), ...
                    'MarkerFaceColor',colors(w,:), ...
                    'DisplayName',['$\lambda/D = ',num2str(lambda_D), ...
                    '$, ',farm_arrangements{a}], ...
                    'HandleVisibility', 'off')
            end
        end

        % No-wave reference
        idx = motion_summary.IsNoWave & ...
            strcmp(motion_summary.Arrangement,farm_arrangements{a}) & ...
            strcmp(motion_summary.DOF,DOFs{d});

        if show_no_wave && any(idx)
            yline(motion_summary.MeanSTD(idx),baseline_styles{a}, ...
                'Color','black','LineWidth',0.8, ...
                'HandleVisibility','off', 'layer', 'bottom', ...
                'HandleVisibility', 'off')

            % Plot a marker at a = 0
            plot(0, motion_summary.MeanSTD(idx),baseline_styles{a}, ...
                    'LineStyle','-','Marker',markers{a}, ...
                    'linewidth', 1, ...
                    'MarkerSize',marker_size,'Color','black', ...
                    'MarkerFaceColor', 'black', ...
                    'DisplayName',['$\lambda/D = ',num2str(lambda_D), ...
                    '$, ',farm_arrangements{a}], ...
                    'HandleVisibility', 'off')

        end
    end

    set(gca,'FontSize',tickFontSize,'TickLabelInterpreter','latex')

    xticks(0:0.05:0.1)
    xlim([-0.01, 0.105])
    ylim([0,Inf])
    box on

    

    if d < 4
        text(0, 8.8, sprintf('%s',motion_names{d}), ...
        'FontSize',labelFontSize,'interpreter', 'latex', 'VerticalAlignment', 'middle')
        xticklabels({})
        yticks(0:2.5:10)
    else
        text(0, 6.95, sprintf('%s',motion_names{d}), ...
        'FontSize',labelFontSize,'interpreter', 'latex', 'VerticalAlignment', 'middle')
        yticks(0:2:10)
    end

    if ~ismember(d,[1,4])
        yticklabels({})
    end

    % ylabel(['Mean $\sigma_{',motion_symbols{d},'}$ [',display_units{d},']'], ...
    %     'Interpreter','latex','FontSize',labelFontSize)

    if d == 1
        ylabel(sprintf('Mean translational\n$\\sigma$ [mm]'),'Interpreter','latex','FontSize',labelFontSize)
    end

    if d == 4
        ylabel(sprintf('Mean rotational\n$\\sigma$ [deg]'),'Interpreter','latex','FontSize',labelFontSize)
    end
    
    grid on
end

% Legend
% Color for wavelengths
hold on
for w = 1:4
    lambda_D = wavelength_map.(wavelength_keys{w});
    label = sprintf('$\\lambda = %1.0fD$', lambda_D);

    plot(nan, nan, 'linewidth', 2, ...
         'linestyle', '-', ...
         'color', colors(w,:), ...
         'DisplayName', label)
end

% plot(nan, nan, 'color', 'white', 'displayname', ' ')

% Marker shape for inline/staggered
for a = 1:2
    % scatter(nan, nan, ...
    %         10, [0.2, 0.2, 0.2] ,markers{a},'filled', ...
    %         'displayname', farm_arrangements{a})

    plot(motion_summary.Amplitude_D(idx), ...
        motion_summary.MeanSTD(idx), ...
        'LineStyle',baseline_styles{a},'Marker',markers{a}, ...
        'linewidth', 1, ...
        'MarkerSize',marker_size,'Color','black', ...
        'MarkerFaceColor','black', ...
        'DisplayName',farm_arrangements{a})
end
hold off


leg = legend('interpreter', 'latex', 'orientation', 'horizontal', 'fontsize', tickFontSize, 'box', 'off', 'location', 'north');
leg.Layout.Tile = 'north';
leg.IconColumnWidth = 15;


xlabel(t_amp,'$a \mathbin{/} D$', ...
    'Interpreter','latex','FontSize',labelFontSize)

ylim(ax_amp(1:3), [0,10])
ylim(ax_amp(4:6), [0,8])


% Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_MeanMotionSTD_vs_Amplitude.pdf';
% pause(3)
% exportgraphics(fig_amp, fullfile(figure_folder, filename), 'resolution', 600)
% close all




%% Plotting in my style
% MOTION STD AGAINST WAVELENGTH

tickFontSize = 8;
labelFontSize = 10;
marker_size = 5;
line_width = 1.1;

show_spacing_points = true;
show_no_wave = true;

% Colors follow wave_steepnesses: 0.06, 0.09, 0.12
% colors = [0.00,0.45,0.70;
%           0.90,0.60,0.00;
%           0.80,0.20,0.40];

colors = [hex2rgb('#f61067');
          hex2rgb('#5e239d');
          hex2rgb('#00f0b5')];

markers = {'o','s'};             % Inline / Staggered
line_styles = {'-','--'};
baseline_colors = [0.3,0.3,0.3;
                   0.6,0.6,0.6];

wavelength_values = cellfun(@(k) wavelength_map.(k),wavelength_keys);
wavelength_values = sort(wavelength_values);


clc; close all
fig_lam = figure('Color','white','Units','centimeters', ...
    'Position',[12,12,16,7.5]);

% Column widths measured in underlying grid tiles
plotCols = 20;
gapCols  = 1;     % Increase for wider gaps

nCols = 3*plotCols + 2*gapCols;

t_lam = tiledlayout(2,nCols, ...
    'Padding','tight','TileSpacing','tight');

ax_lam = gobjects(1,numel(DOFs));

for d = 1:numel(DOFs)

    % Preserve the original order: three plots across each row
    row = floor((d-1)/3) + 1;
    col = mod(d-1,3) + 1;
    
    firstTile = (row-1)*nCols + ...
                (col-1)*(plotCols + gapCols) + 1;
    
    ax_lam(d) = nexttile(t_lam,firstTile,[1,plotCols]);
    hold on

    for a = 1:numel(farm_arrangements)
        for st = 1:numel(wave_steepnesses)

            % Faint markers: individual spacing means
            idx = motion_cases.Used & ~motion_cases.IsNoWave & ...
                strcmp(motion_cases.Arrangement,farm_arrangements{a}) & ...
                strcmp(motion_cases.DOF,DOFs{d}) & ...
                abs(motion_cases.Steepness-wave_steepnesses(st)) < 1e-10;

            if show_spacing_points
                scatter(motion_cases.Wavelength(idx), ...
                    motion_cases.MeanSTD(idx), ...
                    10,colors(st,:),markers{a},'filled', ...
                    'MarkerFaceAlpha',0.2,'MarkerEdgeAlpha',0.2, ...
                    'HandleVisibility','off')
            end

            % Bold curves: average across spacing means
            x = wavelength_values;
            y = nan(size(x));

            for w = 1:numel(x)
                idx = ~motion_summary.IsNoWave & ...
                    strcmp(motion_summary.Arrangement,farm_arrangements{a}) & ...
                    strcmp(motion_summary.DOF,DOFs{d}) & ...
                    abs(motion_summary.Steepness-wave_steepnesses(st)) < 1e-10 & ...
                    motion_summary.Wavelength == x(w);

                if any(idx)
                    y(w) = motion_summary.MeanSTD(idx);
                end
            end

            if any(isfinite(y))
                plot(x,y,'Color',colors(st,:), ...
                    'LineStyle',line_styles{a}, ...
                    'LineWidth',line_width,'Marker',markers{a}, ...
                    'MarkerSize',marker_size,'MarkerFaceColor',colors(st,:), ...
                    'DisplayName',sprintf('$ak = %.2f$, %s', ...
                    wave_steepnesses(st),farm_arrangements{a}), ...
                    'HandleVisibility', 'off')
            end
        end

        % No-wave reference
        idx = motion_summary.IsNoWave & ...
            strcmp(motion_summary.Arrangement,farm_arrangements{a}) & ...
            strcmp(motion_summary.DOF,DOFs{d});

        if show_no_wave && any(idx)
            yline(motion_summary.MeanSTD(idx),line_styles{a}, ...
                'Color', 'black','LineWidth',0.8, ...
                'HandleVisibility','off', 'layer', 'bottom')
        end
    end

    set(gca,'FontSize',tickFontSize,'TickLabelInterpreter','latex', ...
        'XTick',wavelength_values)


    xlim([min(wavelength_values)-0.2,max(wavelength_values)+0.2])
    box on

    if d < 4
        text(2, 8.8, sprintf('%s',motion_names{d}), ...
        'FontSize',labelFontSize,'interpreter', 'latex', 'VerticalAlignment', 'middle')
        xticklabels({})
        yticks(0:2.5:10)
    else
        text(2, 6.95, sprintf('%s',motion_names{d}), ...
        'FontSize',labelFontSize,'interpreter', 'latex', 'VerticalAlignment', 'middle')
        yticks(0:2:10)
    end

    if ~ismember(d,[1,4])
        yticklabels({})
    end

    % ylabel(['Mean $\sigma_{',motion_symbols{d},'}$ [',display_units{d},']'], ...
    %     'Interpreter','latex','FontSize',labelFontSize)

    if d == 1
        ylabel(sprintf('Mean translational\n$\\sigma$ [mm]'),'Interpreter','latex','FontSize',labelFontSize)
    end

    if d == 4
        ylabel(sprintf('Mean rotational\n$\\sigma$ [deg]'),'Interpreter','latex','FontSize',labelFontSize)
    end

    % if d == 1
    %     lg = legend('Interpreter','latex','FontSize',7, ...
    %         'Box','off','NumColumns',3);
    %     lg.Layout.Tile = 'north';
    % end

    if d == 1
        ylabel(sprintf('Mean translational\n$\\sigma$ [mm]'),'Interpreter','latex','FontSize',labelFontSize)
    end

    if d == 4
        ylabel(sprintf('Mean rotational\n$\\sigma$ [deg]'),'Interpreter','latex','FontSize',labelFontSize)
    end

    grid on
end

% Legend
% Color for steepness
hold on
for w = 1:3
    lambda_D = wavelength_map.(wavelength_keys{w});
    label = sprintf('$ak = %1.2f$', wave_steepnesses(w));

    plot(nan, nan, 'linewidth', 2, ...
         'linestyle', '-', ...
         'color', colors(w,:), ...
         'DisplayName', label)
end

% plot(nan, nan, 'color', 'white', 'displayname', ' ')

% Marker shape for inline/staggered
for a = 1:2
    % scatter(nan, nan, ...
    %         10, [0.2, 0.2, 0.2] ,markers{a},'filled', ...
    %         'displayname', farm_arrangements{a})

    plot(motion_summary.Amplitude_D(idx), ...
        motion_summary.MeanSTD(idx), ...
        'LineStyle',baseline_styles{a},'Marker',markers{a}, ...
        'linewidth', 1, ...
        'MarkerSize',marker_size,'Color','black', ...
        'MarkerFaceColor','black', ...
        'DisplayName',farm_arrangements{a})
end
hold off

leg = legend('interpreter', 'latex', 'orientation', 'horizontal', 'fontsize', tickFontSize, 'box', 'off', 'location', 'north');
leg.Layout.Tile = 'north';
leg.IconColumnWidth = 15;

xlabel(t_lam,'$\lambda \mathbin{/} D$', ...
    'Interpreter','latex','FontSize',labelFontSize)

% Optional individual-panel adjustments:
ylim(ax_lam(1:3), [0,10])
ylim(ax_lam(4:6), [0,8])


% Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_MeanMotionSTD_vs_Wavelength.pdf';
% pause(3)
% exportgraphics(fig_lam, fullfile(figure_folder, filename), 'resolution', 600)
% close all



%% LOCAL PLOTTING HELPERS (included in this same standalone file)
function add_baselines(ax,S,DOF,arrangements,show_reference,colors,styles)
if ~show_reference, return; end
for a = 1:numel(arrangements)
    idx = strcmp(S.Arrangement,arrangements{a}) & strcmp(S.DOF,DOF) & S.IsNoWave;
    if any(idx)
        yline(ax,S.MeanSTD(idx),styles{a},'Color',colors(a,:), ...
            'LineWidth',0.8,'HandleVisibility','off');
    end
end
end

function format_motion_axis(ax,d,names,symbols,units,tick_size,label_size)
set(ax,'FontSize',tick_size,'TickLabelInterpreter','latex','Layer','top');
box(ax,'on')
title(ax,sprintf('(%c) %s',char('a'+d-1),names{d}), ...
    'FontSize',label_size,'FontWeight','normal');
% sprintf needs doubled backslashes for LaTeX commands.
ylabel(ax,sprintf('Mean $\\sigma_{%s}$ [%s]',symbols{d},units{d}), ...
    'Interpreter','latex','FontSize',label_size);
limits = ylim(ax); ylim(ax,[0,max(limits(2),eps)]);
end

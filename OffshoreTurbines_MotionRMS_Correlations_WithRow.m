%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MOTION RMS: CORRELATION WITH EXPERIMENTAL PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run after loading full_tracking in your existing script.
% One observation = one wave case, spacing, and center turbine.
% RMS is computed from the mean-subtracted tracking signal.
% Pool rows 1-4; analyze each farm arrangement and DOF separately.
% RowNumber is an ordinal predictor of downstream row position.
% Requires Statistics and Machine Learning Toolbox.

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS AND NAMING CONVENTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; close all; clear

% Paths
addpath("/Users/zeinsadek/Documents/MATLAB/MatlabFunctions")
addpath("/Users/zeinsadek/Documents/MATLAB/colormaps")
addpath('/Users/zeinsadek/Documents/MATLAB/colormaps/slanCM')

offshore_path = "/Users/zeinsadek/Desktop/Experiments/Offshore";
tracking_path = fullfile(offshore_path, "Tracking/Data/Matfiles");

% Farm layout + Data filter version
farm_arrangement = "Inline";
harmonic_cutoff = 2;


% Number of turbines based on arrangement
turbine_catalog.Inline.turbines = 1:12;
turbine_catalog.Staggered.turbines = 1:10;

% Center turbines based on arrangement
turbine_catalog.Inline.centers = [2,5,8,10];
turbine_catalog.Staggered.centers = [2,4,7,9];

% Get farm layout info
turbines = turbine_catalog.(farm_arrangement).turbines;
centers = turbine_catalog.(farm_arrangement).centers;

% Farm spacings
farm_spacings = [5, 4.5, 4, 3.5, 3];

% Load tracking
tracking_file = sprintf('OffshoreTracking_AllDataCombined_SavitskyGolay_Cutoff_%1.0f.mat', harmonic_cutoff);
full_tracking = load(fullfile(tracking_path, "AllData", tracking_file));
full_tracking = full_tracking.tracking;

% Load Savitsky-Golay filter design
filterspecs = full_tracking.FilterDesign;

% Load data for specific layout
tracking = full_tracking.(farm_arrangement);

clear offshore_path tracking_file

assert(exist('full_tracking', 'var') == 1, ...
    'First load full_tracking using your existing tracking script.');
assert(exist('partialcorr', 'file') == 2, ...
    'This script requires Statistics and Machine Learning Toolbox.');

farm_arrangements = {'Inline', 'Staggered'};
turbine_catalog.Inline.centers = [2,5,8,10];
turbine_catalog.Staggered.centers = [2,4,7,9];

DOFs = {'x_kal', 'y_kal', 'z_kal', ...
        'roll_kal', 'pitch_kal', 'yaw_kal'};
motion_names = {'Surge', 'Heave', 'Sway', 'Roll', 'Pitch', 'Yaw'};
parameter_names = {'Wavelength', 'Steepness', 'Spacing', 'RowNumber'};
parameter_labels = {'Wavelength', 'Steepness', 'Spacing', 'Row number'};
num_parameters = length(parameter_names);

% Main wavelength set is available across the farm spacings.
% Set true to also include LM25 and LM33 where available (SX50).
include_edge_cases = false;

wavelength_map = struct('LM2', 2, 'LM3', 3, 'LM4', 4, ...
                       'LM5', 5, 'LM25', 2.5, 'LM33', 5/1.5);




%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COLLECT RMS VALUES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

motion_records = cell(0,8);

for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking, arrangement), continue; end
    spacings = fieldnames(full_tracking.(arrangement));

    for s = 1:length(spacings)
        spacing = spacings{s};
        if isempty(regexp(spacing, '^SX\d+$', 'once')), continue; end
        spacing_value = str2double(spacing(3:end)) / 10;
        waves = fieldnames(full_tracking.(arrangement).(spacing));

        for w = 1:length(waves)
            wave = waves{w};
            tokens = regexp(wave, '^(LM\d+)_AK(\d+)$', 'tokens', 'once');
            if isempty(tokens), continue; end
            wavelength_name = tokens{1};
            if ~isfield(wavelength_map, wavelength_name), continue; end
            if ~include_edge_cases && ismember(wavelength_name, {'LM25','LM33'})
                continue
            end
            wavelength_value = wavelength_map.(wavelength_name);
            steepness_value = str2double(tokens{2}) / 100;

            case_data = full_tracking.(arrangement).(spacing).(wave);
            for r = 1:4
                turbine = turbine_catalog.(arrangement).centers(r);
                if turbine > numel(case_data), continue; end

                for d = 1:length(DOFs)
                    DOF = DOFs{d};
                    if ~isfield(case_data(turbine), DOF), continue; end
                    signal = double(case_data(turbine).(DOF)(:));
                    signal = signal(isfinite(signal));
                    if numel(signal) < 3, continue; end

                    signal = signal - mean(signal);
                    rms_value = sqrt(mean(signal.^2));
                    motion_records(end+1,:) = {arrangement, r, turbine, ...
                        motion_names{d}, spacing_value, wavelength_value, ...
                        steepness_value, rms_value};
                end
            end
        end
    end
end

assert(~isempty(motion_records), 'No matching motion records were found.');
motion_data = cell2table(motion_records, 'VariableNames', ...
    {'Arrangement','RowNumber','Turbine','DOF', ...
     'Spacing','Wavelength','Steepness','RMS'});

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CORRELATIONS: POOL ALL ROWS WITHIN EACH ARRANGEMENT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

correlation_records = cell(0,8);
rho_all = nan(6,num_parameters,2);
partial_all = nan(6,num_parameters,2);

for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};
    for d = 1:length(DOFs)
        selection = strcmp(motion_data.Arrangement, arrangement) & ...
                    strcmp(motion_data.DOF, motion_names{d});
        X = motion_data{selection, parameter_names};
        Y = motion_data.RMS(selection);
        n = length(Y);
        rho = nan(1,num_parameters);
        rho_partial = nan(1,num_parameters);

        if n > num_parameters + 2 && numel(unique(Y)) > 1
            for p = 1:num_parameters
                if numel(unique(X(:,p))) < 2, continue; end
                rho(p) = corr(X(:,p), Y, 'Type', 'Spearman');

                % Retain varying controls and check identifiability.
                controls = X(:, setdiff(1:num_parameters, p));
                controls = controls(:, std(controls,0,1) > 0);
                ranked = tiedrank([controls, X(:,p)]);
                design = [ones(n,1), ranked];
                if rank(design) < size(design,2), continue; end
                if isempty(controls)
                    rho_partial(p) = rho(p);
                else
                    rho_partial(p) = partialcorr(X(:,p), Y, controls, ...
                        'Type', 'Spearman');
                end
            end
        end

        rho_all(d,:,a) = rho;
        partial_all(d,:,a) = rho_partial;
        strength = abs(rho_partial);
        strength(~isfinite(strength)) = -Inf;
        [~, order] = sort(strength, 'descend');

        for k = 1:num_parameters
            p = order(k);
            ranking = k;
            if ~isfinite(rho_partial(p)), ranking = NaN; end
            correlation_records(end+1,:) = {arrangement, ...
                motion_names{d}, parameter_names{p}, n, rho(p), ...
                rho_partial(p), abs(rho_partial(p)), ranking};
        end
    end
end

correlation_results = cell2table(correlation_records, 'VariableNames', ...
    {'Arrangement','DOF','Parameter','N','Spearman', ...
     'PartialSpearman','AbsPartial','Rank'});

% Rankings compare all four parameters within each DOF and arrangement.
disp(correlation_results)


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT CORRELATIONS WITH ALL FOUR PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure('color', 'white')
tiledlayout(2,2, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle('Motion RMS correlations: Rows 1-4 pooled')
colormap([linspace(0.15,1,128)', linspace(0.35,1,128)', ones(128,1); ...
          ones(128,1), linspace(1,0.25,128)', linspace(1,0.15,128)']);

for a = 1:length(farm_arrangements)
    for method = 1:2
        nexttile
        if method == 1
            values = rho_all(:,:,a);
            method_name = 'Spearman';
        else
            values = partial_all(:,:,a);
            method_name = 'Partial Spearman';
        end
        img = imagesc(values, [-1,1]);
        img.AlphaData = isfinite(values);
        set(gca, 'XTick', 1:num_parameters, 'XTickLabel', parameter_labels, ...
            'YTick', 1:6, 'YTickLabel', motion_names, 'FontSize', 10)
        title(sprintf('%s: %s', farm_arrangements{a}, method_name))
        colorbar
        for d = 1:6
            for p = 1:num_parameters
                if ~isfinite(values(d,p)), continue; end
                text(p,d,sprintf('%+.2f',values(d,p)), ...
                    'HorizontalAlignment','center', 'Color','black');
            end
        end
    end
end

% Interpretation:
% Rank 1 = largest absolute partial Spearman correlation within this DOF,
% layout, pooling all rows. Screens monotonic associations, not causal importance.
% Each partial correlation adjusts for the OTHER THREE parameters.
% Row number measures an overall monotonic downstream trend; nonmonotonic
% differences between individual rows may have a small rank correlation.
% Rows from the same experiment are related observations. N is descriptive;
% inferential uncertainty would require experiment-level clustered resampling.
% Positive = RMS generally increases with the parameter; negative = decreases.
% Blank cells / NaN = insufficient variation, data, or identifiable controls.
% Uses total fluctuation RMS, not wave-band RMS. Apply your existing tracking
% quality exclusions before this analysis; finite values alone are not QC.
% LM0 is excluded: no-wave is a separate reference, not zero wavelength.
% N counts case-level RMS values, not time samples or independent repeats.



%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PAPER PLOT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tickFontSize = 8;
labelFontSize = 10;

parameter_labels_latex = {'$\lambda$', '$ak$', '$S_{x}$', 'Row \, #'};
motion_names_latex = {'$\Delta x$', '$\Delta y$', '$\Delta z$', '$\varphi$', '$\theta$', '$\psi$'};


clc; close all
fig = figure('color', 'white',  'units', 'centimeters', 'position', [10, 10, 16, 4.2]);
tiledlayout(1,2, 'TileSpacing', 'compact', 'Padding', 'compact');
colormap(slanCM('bwr'))

for a = 1:length(farm_arrangements)
    for method = 1
        h(a) = nexttile;

        if method == 1
            values = rho_all(:,:,a);
            method_name = 'Spearman';
        else
            values = partial_all(:,:,a);
            method_name = 'Partial Spearman';
        end
        img = imagesc(values, [-1,1]);
        img.AlphaData = isfinite(values);

        set(gca, 'XTick', 1:num_parameters, 'XTickLabel', parameter_labels_latex, ...
                'YTick', 1:6, 'YTickLabel', motion_names_latex, 'FontSize', labelFontSize, 'ticklabelinterpreter', 'latex')

        ax = gca;
        ax.XAxis.TickLength = [0 0]; % hides x-axis tick marks
        ax.YAxis.TickLength = [0 0]; % hides y-axis tick marks

        % title(sprintf('%s: %s', farm_arrangements{a}, method_name), 'fontsize', labelFontSize)
        title(sprintf('%s', farm_arrangements{a}), 'fontsize', labelFontSize, 'interpreter', 'latex')

        xline([0.5, 1.5, 2.5, 3.5], 'color', 'black', 'linestyle', '-', 'linewidth', 0.25)
        yline([1.5, 2.5, 3.5, 4.5, 5.5], 'color', 'black', 'linestyle', '-', 'linewidth', 0.25)

        if a == 2
            C = colorbar;
            C.TickLabelInterpreter = 'latex'; 
            C.FontSize = tickFontSize;
        end
        for d = 1:6
            for p = 1:num_parameters
                if ~isfinite(values(d,p)), continue; end
                text(p,d,sprintf('%+.2f',values(d,p)), ...
                    'HorizontalAlignment','center', 'Color','black', 'interpreter', 'latex', 'fontsize', tickFontSize);
            end
        end
    end
end


% addPanelLabelsFixed(fig, h, {'a', 'b'}, 'FontSize', 10, 'OffsetPts', [-18,-2])
addPanelLabelsFixed(fig, h, {'a', 'b'}, 'FontSize', 10, 'OffsetPts', [-30,-2])




% Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_OverallCorrelations.pdf';
% pause(3)
% exportgraphics(fig, fullfile(figure_folder, filename), 'resolution', 600)
% close all






%% Functions

function hAnn = addPanelLabelsFixed(fig, ax, labels, varargin)
% Places (a),(b),... just outside top-left with FIXED physical offsets.
%
% fig    : figure handle (e.g., totalFigure)
% ax     : array of axes handles
% labels : {'a','b',...} or ["a","b",...]
%
% Name-value:
% 'OffsetPts' : [dx dy] in points (default [-10 6])  (left, up)
% 'FontSize'  : default 12
% 'FontName'  : default 'Times New Roman'

p = inputParser;
addParameter(p,'OffsetPts',[-10 6]);
addParameter(p,'FontSize',12);
addParameter(p,'FontName','Times New Roman');
parse(p,varargin{:});

labels = string(labels);
offPts = p.Results.OffsetPts;

ppi = get(0,'ScreenPixelsPerInch');
offPx = offPts/72 * ppi;   % points -> pixels

hAnn = gobjects(numel(ax),1);

for k = 1:numel(ax)
    if ~isgraphics(ax(k),'axes'), continue; end

    % Axes outer position in figure pixels
    op = getpixelposition(ax(k), true);  % [x y w h] in pixels relative to figure

    % Anchor point: outside top-left of axes
    x = op(1) + offPx(1);
    y = op(2) + op(4) + offPx(2);

    % TeX gives roman parentheses + italic letter
    str = sprintf('(\\it%s\\rm)', labels(k));

    hAnn(k) = annotation(fig,'textbox', ...
        'Units','pixels', ...
        'Position',[x y 40 20], ...   % small box; big enough for "(a)"
        'String',str, ...
        'Interpreter','tex', ...
        'FontName',p.Results.FontName, ...
        'FontSize',p.Results.FontSize, ...
        'LineStyle','none', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom');
    end
end
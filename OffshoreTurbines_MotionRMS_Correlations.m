%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MOTION RMS: CORRELATION WITH EXPERIMENTAL PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run after loading full_tracking in your existing script.
% One observation = one wave case, spacing, and center turbine.
% RMS is computed from the mean-subtracted tracking signal.
% Analyze each farm arrangement and turbine row separately.
% Requires Statistics and Machine Learning Toolbox.

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS AND NAMING CONVENTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
parameter_names = {'Spacing', 'Wavelength', 'Steepness'};

% Main wavelength set is available across the farm spacings.
% Set true to also include LM25 and LM33 where available (SX50).
include_edge_cases = false;
row_to_plot = 4;                       % 1, 2, 3, or 4
assert(ismember(row_to_plot, 1:4), 'row_to_plot must be 1 to 4.');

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
% CORRELATIONS: EACH ARRANGEMENT, ROW, AND DOF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

correlation_records = cell(0,9);
rho_all = nan(6,3,4,2);
partial_all = nan(6,3,4,2);

for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};
    for r = 1:4
        for d = 1:length(DOFs)
            selection = strcmp(motion_data.Arrangement, arrangement) & ...
                        motion_data.RowNumber == r & ...
                        strcmp(motion_data.DOF, motion_names{d});
            X = motion_data{selection, parameter_names};
            Y = motion_data.RMS(selection);
            n = length(Y);
            rho = nan(1,3);
            rho_partial = nan(1,3);

            if n > 5 && numel(unique(Y)) > 1
                for p = 1:3
                    if numel(unique(X(:,p))) < 2, continue; end
                    rho(p) = corr(X(:,p), Y, 'Type', 'Spearman');

                    % Retain varying controls and check identifiability.
                    controls = X(:, setdiff(1:3, p));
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

            rho_all(d,:,r,a) = rho;
            partial_all(d,:,r,a) = rho_partial;
            strength = abs(rho_partial);
            strength(~isfinite(strength)) = -Inf;
            [~, order] = sort(strength, 'descend');

            for k = 1:3
                p = order(k);
                ranking = k;
                if ~isfinite(rho_partial(p)), ranking = NaN; end
                correlation_records(end+1,:) = {arrangement, r, ...
                    motion_names{d}, parameter_names{p}, n, rho(p), ...
                    rho_partial(p), abs(rho_partial(p)), ranking};
            end
        end
    end
end

correlation_results = cell2table(correlation_records, 'VariableNames', ...
    {'Arrangement','RowNumber','DOF','Parameter','N','Spearman', ...
     'PartialSpearman','AbsPartial','Rank'});

% Full rankings for every row remain in correlation_results.
disp(correlation_results(correlation_results.RowNumber == row_to_plot,:))

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT CORRELATIONS FOR THE SELECTED ROW
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure('color', 'white')
tiledlayout(2,2, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle(sprintf('Motion RMS correlations: Row %d', row_to_plot))
colormap([linspace(0.15,1,128)', linspace(0.35,1,128)', ones(128,1); ...
          ones(128,1), linspace(1,0.25,128)', linspace(1,0.15,128)']);

for a = 1:length(farm_arrangements)
    for method = 1:2
        nexttile
        if method == 1
            values = rho_all(:,:,row_to_plot,a);
            method_name = 'Spearman';
        else
            values = partial_all(:,:,row_to_plot,a);
            method_name = 'Partial Spearman';
        end
        img = imagesc(values, [-1,1]);
        img.AlphaData = isfinite(values);
        set(gca, 'XTick', 1:3, 'XTickLabel', parameter_names, ...
            'YTick', 1:6, 'YTickLabel', motion_names, 'FontSize', 10)
        title(sprintf('%s: %s', farm_arrangements{a}, method_name))
        colorbar
        for d = 1:6
            for p = 1:3
                if ~isfinite(values(d,p)), continue; end
                text(p,d,sprintf('%+.2f',values(d,p)), ...
                    'HorizontalAlignment','center', 'Color','black');
            end
        end
    end
end

% Interpretation:
% Rank 1 = largest absolute partial Spearman correlation within this DOF,
% row, and layout. This screens monotonic associations, not causal importance.
% Positive = RMS generally increases with the parameter; negative = decreases.
% Blank cells / NaN = insufficient variation, data, or identifiable controls.
% Uses total fluctuation RMS, not wave-band RMS. Apply your existing tracking
% quality exclusions before this analysis; finite values alone are not QC.
% LM0 is excluded: no-wave is a separate reference, not zero wavelength.
% N counts case-level RMS values, not time samples or independent repeats.

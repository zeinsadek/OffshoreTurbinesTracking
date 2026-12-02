%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MOTION RMS: FOUR-FACTOR ANOVA
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run after loading full_tracking using your existing tracking script.
% One response = mean-subtracted RMS for one center turbine and wave case.
% Separate models for each DOF and each farm arrangement.
% Wavelength, steepness, spacing, and row are CATEGORICAL factors.
% Requires Statistics and Machine Learning Toolbox.
%
% Default: mixed-effects ANOVA, with a random intercept shared by the
% four rows of each experimental case. This is an additive model and
% assumes the remaining residuals are independent with common variance.
% Ordinary ANOVA is available for comparison, but assumes independent rows.
%
% RunID assumes each arrangement/spacing/wave entry represents ONE run.
% If entries pool independent repeats, recover the repeat-level RMS and
% actual run IDs before using this script for inferential analysis.
% One center turbine per row means row and turbine identity are confounded.
% With no independent repeats, unexplained condition interactions contribute
% to the error variation; this does not create experimental replication.

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS AND NAMING CONVENTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

assert(exist('full_tracking', 'var') == 1, ...
    'First load full_tracking using your existing tracking script.');
assert(exist('anovan', 'file') == 2 && exist('fitlme', 'file') == 2, ...
    'This script requires Statistics and Machine Learning Toolbox.');

analysis_method = 'mixed';          % 'mixed' (default) or 'ordinary'
use_log_rms = false;                 % true: analyze log(RMS); excludes RMS <= 0
include_interactions = false;       % Adds wavelength x steepness and wavelength x row
include_edge_cases = false;         % true: also include LM25 / LM33 at SX50
make_diagnostics = true;
alpha = 0.05;

assert(ismember(analysis_method, {'mixed','ordinary'}), ...
    'analysis_method must be mixed or ordinary.');

farm_arrangements = {'Inline', 'Staggered'};
turbine_catalog.Inline.centers = [2,5,8,10];
turbine_catalog.Staggered.centers = [2,4,7,9];

DOFs = {'x_kal', 'y_kal', 'z_kal', ...
        'roll_kal', 'pitch_kal', 'yaw_kal'};
motion_names = {'Surge', 'Heave', 'Sway', 'Roll', 'Pitch', 'Yaw'};
factor_names = {'Wavelength', 'Steepness', 'Spacing', 'RowNumber'};
factor_labels = {'Wavelength', 'Steepness', 'Spacing', 'Row number'};
wavelength_map = struct('LM2', 2, 'LM3', 3, 'LM4', 4, ...
                       'LM5', 5, 'LM25', 2.5, 'LM33', 5/1.5);

% Explicit term matrix used by ordinary ANOVA. Avoid a saturated model.
term_matrix = eye(4);
term_names = factor_names;
fixed_formula = 'Response ~ Wavelength + Steepness + Spacing + RowNumber';
if include_interactions
    term_matrix = [term_matrix; 1,1,0,0; 1,0,0,1];
    term_names = [term_names, {'Wavelength:Steepness','Wavelength:RowNumber'}];
    fixed_formula = [fixed_formula, ...
        ' + Wavelength:Steepness + Wavelength:RowNumber'];
end
num_terms = length(term_names);

if use_log_rms
    response_label = 'log(RMS)';
else
    response_label = 'RMS';
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COLLECT RMS VALUES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

anova_records = cell(0,10);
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
            run_id = sprintf('%s_%s_%s', arrangement, spacing, wave);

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
                    anova_records(end+1,:) = {arrangement, r, turbine, ...
                        motion_names{d}, spacing_value, wavelength_value, ...
                        steepness_value, rms_value, run_id, numel(signal)};
                end
            end
        end
    end
end

assert(~isempty(anova_records), 'No matching motion records were found.');
anova_data = cell2table(anova_records, 'VariableNames', ...
    {'Arrangement','RowNumber','Turbine','DOF','Spacing','Wavelength', ...
     'Steepness','RMS','RunID','NSamples'});

% Preserve raw RMS and numerical factors in anova_data.
% Apply your established bad-tracking exclusions here before fitting.
% Removing nonfinite samples alone does not identify noisy tracking records.

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIT MODELS AND TEST FACTORS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

anova_models = struct;
anova_tables = struct;
anova_diagnostics = struct;
result_records = cell(0,11);
status_records = cell(0,4);

fprintf('\nMotion %s: %s ANOVA\n', response_label, analysis_method)
if strcmp(analysis_method, 'ordinary')
    warning('Ordinary ANOVA assumes independent rows; use mixed for run grouping.');
end

for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};
    for d = 1:length(DOFs)
        DOF = DOFs{d};
        selection = strcmp(anova_data.Arrangement, arrangement) & ...
                    strcmp(anova_data.DOF, motion_names{d});
        T = anova_data(selection,:);
        T = T(isfinite(T.RMS),:);
        if use_log_rms
            n_removed = sum(T.RMS <= 0);
            if n_removed > 0
                warning('%s / %s: excluded %d nonpositive RMS values.', ...
                    arrangement, motion_names{d}, n_removed);
            end
            T = T(T.RMS > 0,:);
            T.Response = log(T.RMS);
        else
            T.Response = T.RMS;
        end

        try
            assert(height(T) > 6 && numel(unique(T.Response)) > 1, ...
                'Insufficient observations or response variation.');
            for p = 1:4
                assert(numel(unique(T.(factor_names{p}))) > 1, ...
                    'Each factor must have at least two available levels.');
                T.(factor_names{p}) = categorical(T.(factor_names{p}));
            end
            T.RunID = categorical(T.RunID);
            num_runs = numel(categories(T.RunID));

            if strcmp(analysis_method, 'mixed')
                assert(num_runs > 1 && height(T) > num_runs, ...
                    'Mixed model requires multiple cases and repeated row measurements.');
                formula = [fixed_formula, ' + (1|RunID)'];
                mdl = fitlme(T, formula, 'FitMethod', 'REML', ...
                    'DummyVarCoding', 'effects');
                % Effects contrasts give omnibus Type III fixed-effect tests.
                A = anova(mdl, 'DFMethod', 'satterthwaite');
                anova_models.(arrangement).(DOF) = mdl;
                model_terms = string(A.Term);
                P = nan(num_terms,1);
                F = nan(num_terms,1);
                DF1 = nan(num_terms,1);
                DF2 = nan(num_terms,1);
                for k = 1:num_terms
                    hit = find(model_terms == string(term_names{k}), 1);
                    if isempty(hit)
                        % Accommodate reversed naming of two-factor interactions.
                        bits = split(string(term_names{k}), ':');
                        if numel(bits) == 2
                            hit = find(model_terms == join(flipud(bits), ':'), 1);
                        end
                    end
                    assert(~isempty(hit), 'Expected ANOVA term was not returned.');
                    P(k) = A.pValue(hit);
                    F(k) = A.FStat(hit);
                    DF1(k) = A.DF1(hit);
                    DF2(k) = A.DF2(hit);
                end
                residual = residuals(mdl);
                fitted_value = fitted(mdl);
            else
                groups = cell(1,4);
                for p = 1:4
                    groups{p} = T.(factor_names{p});
                end
                [P,A,stats] = anovan(T.Response, groups, ...
                    'model', term_matrix, 'sstype', 3, ...
                    'varnames', factor_names, 'display', 'off');
                % Keep the complete ordinary ANOVA table and multcompare stats.
                anova_models.(arrangement).(DOF) = stats;
                headers = string(A(1,:));
                f_col = find(strcmpi(headers, 'F'), 1);
                df_col = find(strcmpi(headers, 'd.f.') | strcmpi(headers, 'df'), 1);
                assert(~isempty(f_col) && ~isempty(df_col), ...
                    'Could not identify ANOVA table columns.');
                error_row = find(strcmpi(string(A(:,1)), 'Error'), 1);
                assert(~isempty(error_row) && A{error_row,df_col} > 0, ...
                    'Model has no residual degrees of freedom.');
                F = cell2mat(A(2:num_terms+1,f_col));
                DF1 = cell2mat(A(2:num_terms+1,df_col));
                DF2 = repmat(A{error_row,df_col}, num_terms,1);
                residual = stats.resid(:);
                fitted_value = T.Response - residual;
            end

            anova_tables.(arrangement).(DOF) = A;
            anova_diagnostics.(arrangement).(DOF).Residuals = residual;
            anova_diagnostics.(arrangement).(DOF).Fitted = fitted_value;
            anova_diagnostics.(arrangement).(DOF).Data = T;
            for k = 1:num_terms
                result_records(end+1,:) = {arrangement, motion_names{d}, ...
                    term_names{k}, analysis_method, height(T), num_runs, ...
                    F(k), DF1(k), DF2(k), P(k), response_label};
            end
            status_records(end+1,:) = {arrangement, motion_names{d}, 'Fitted', ''};
            fprintf('%s / %s: %d RMS values, %d cases\n', ...
                arrangement, motion_names{d}, height(T), num_runs)
        catch ME
            status_records(end+1,:) = {arrangement, motion_names{d}, 'Failed', ME.message};
            warning('%s / %s: %s', arrangement, motion_names{d}, ME.message)
        end
    end
end

anova_status = cell2table(status_records, 'VariableNames', ...
    {'Arrangement','DOF','Status','Message'});
assert(~isempty(result_records), ...
    'All models failed. Inspect anova_status and the warnings.');
anova_results = cell2table(result_records, 'VariableNames', ...
    {'Arrangement','DOF','Term','Method','N','NCases', ...
     'F','DF1','DF2','PValue','Response'});

% Holm correction across ALL returned tests (both layouts, all six DOFs,
% and all included main/interaction terms). No extra toolbox required.
anova_results.PHolm = holm_adjust(anova_results.PValue);
anova_results.Significant = anova_results.PHolm < alpha;
disp(anova_results)
if any(strcmp(anova_status.Status, 'Failed'))
    disp(anova_status)
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT ADJUSTED P-VALUES: MAIN EFFECTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure('color', 'white', 'Position', [100,100,1000,430])
tiledlayout(1,2, 'TileSpacing', 'compact', 'Padding', 'compact');
sgtitle(sprintf('%s ANOVA of %s: Holm-adjusted p-values', ...
    analysis_method, response_label))
colormap(parula(256))

for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};
    nexttile
    values = nan(6,4);
    for d = 1:6
        for p = 1:4
            selection = strcmp(anova_results.Arrangement, arrangement) & ...
                        strcmp(anova_results.DOF, motion_names{d}) & ...
                        strcmp(anova_results.Term, factor_names{p});
            if any(selection)
                values(d,p) = anova_results.PHolm(selection);
            end
        end
    end
    % Color represents -log10(p), capped at 4; text gives adjusted p.
    score = min(-log10(max(values,realmin)),4);
    img = imagesc(score, [0,4]);
    img.AlphaData = isfinite(values);
    set(gca, 'XTick', 1:4, 'XTickLabel', factor_labels, ...
        'YTick', 1:6, 'YTickLabel', motion_names, 'FontSize', 10)
    title(arrangement)
    cb = colorbar;
    cb.Label.String = '-log10(adjusted p), capped at 4';
    for d = 1:6
        for p = 1:4
            if ~isfinite(values(d,p)), continue; end
            label = sprintf('%.2g', values(d,p));
            if values(d,p) < alpha, label = [label, '*']; end
            text(p,d,label, 'HorizontalAlignment','center', ...
                'BackgroundColor','white', 'Margin',1, 'FontSize',8);
        end
    end
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RESIDUAL DIAGNOSTICS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if make_diagnostics
    for a = 1:length(farm_arrangements)
        arrangement = farm_arrangements{a};
        figure('color', 'white', 'Position', [100,50,850,1050])
        tiledlayout(6,2, 'TileSpacing','compact', 'Padding','compact');
        sgtitle(sprintf('%s: %s ANOVA residuals', arrangement, analysis_method))
        for d = 1:6
            DOF = DOFs{d};
            if ~isfield(anova_diagnostics, arrangement) || ...
                    ~isfield(anova_diagnostics.(arrangement), DOF)
                nexttile; axis off
                nexttile; axis off
                continue
            end
            diag_data = anova_diagnostics.(arrangement).(DOF);
            nexttile
            scatter(diag_data.Fitted, diag_data.Residuals, 12, 'filled')
            yline(0, '--k')
            title(motion_names{d})
            xlabel('Fitted response'); ylabel('Residual')
            nexttile
            qqplot(diag_data.Residuals)
            title([motion_names{d}, ': normal Q-Q'])
        end
    end
end

% Outputs retained in workspace:
% anova_data        : RMS observations and experimental parameters
% anova_results     : F-tests, raw p-values, Holm p-values, significance flags
% anova_tables      : complete ANOVA table for each model
% anova_models      : fitted mixed models (or ordinary anovan stats)
% anova_status      : explicit success/failure for each DOF and layout
% anova_diagnostics: residuals, fitted responses, and model input tables
%
% A small p-value supports differences among factor levels. It gives neither
% their direction nor their practical size; do not rank importance by p-value.
% If interactions are enabled, interpret main effects alongside interactions.
% Inspect residual plots before reporting inference; log RMS is an option,
% not an automatic correction for unequal variance or dependence.
% A shared run intercept represents one possible within-run covariance model;
% it does not capture every possible relationship between turbine rows.
% No-wave cases are excluded. Edge cases are excluded by default because
% LM25/LM33 occur only at SX50, leaving missing wavelength-spacing cells.

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTION: HOLM MULTIPLE-TEST ADJUSTMENT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function adjusted = holm_adjust(p)
    adjusted = nan(size(p));
    valid = find(isfinite(p));
    [sorted_p, order] = sort(p(valid));
    m = numel(sorted_p);
    if m == 0, return; end
    corrected = min(1, cummax((m:-1:1)' .* sorted_p));
    adjusted(valid(order)) = corrected;
end

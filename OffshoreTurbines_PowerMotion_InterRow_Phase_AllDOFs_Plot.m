%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OFFSHORE TURBINES: INTER-ROW MOTION COHERENCE AND PHASE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Standalone script; requires Signal Processing Toolbox.
% Reuses full_tracking, or loads it exactly as in the intra-turbine script.
%
% DEFAULT: one representative turbine per row, using your existing centers.
% All six DOFs are computed separately for adjacent row pairs.
% No signals, spacings, wavelengths, layouts, or phase angles are pooled.
%
% IMPORTANT: turbine records must share the SAME sampling clock and start.
% The supplied time vectors are checked for alignment and regular sampling.
% Equal time vectors still assume the acquisitions share a physical clock.
% Unequal lengths are rejected; only jointly finite intervals are retained.
%
% Phase convention: positive = downstream motion LAGS upstream motion.
% MATLAB cpsd(upstream,downstream) uses X*conj(Y), giving this convention.
% For waves propagating downstream: expected lag = 2*pi*DeltaX/lambda.
% Phase residual = angle(exp(1i*(measured lag - expected lag))).
% Both phase lag and equivalent delay are ambiguous by integer wave cycles.
%
% Outputs:
% interrow_spectra.Inline.SX45.LM4_AK12.R1_R2.pitch_kal
% interrow_results : one row per layout/spacing/wave/row-pair/DOF, incl. QC
% interrow_figures : figure handles
% row_pair_catalog: explicit row and turbine mapping
%
% Main wave-frequency metrics are evaluated at the EXACT specified forcing
% frequency using the same Welch segments, rather than a nearest FFT bin.
% Full spectra use the same pwelch/cpsd settings as the original MSC script.
% PhaseMask is a practical coherence screen, NOT a significance test.
% Bootstrap intervals are approximate paired moving-block intervals over
% Welch segment cross-products; block length and segment counts are stored.
% They describe within-record sampling variability, not between-run error.

close all; clc; clear

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS AND NAMING CONVENTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

offshore_path = "/Users/zeinsadek/Desktop/Experiments/Offshore";
harmonic_cutoff = 5;
farm_arrangements = {'Inline', 'Staggered'};
farm_spacings = [5, 4.5, 4, 3.5, 3];
wavelengths = [2, 3, 4, 5]; % Add 25 and 33 for SX50-only cases.
wave_steepnesses = [0.06, 0.09, 0.12];

% Explicit row ordering, copied from your supplied scripts.
% Check these IDs against your physical layout before interpreting results.
row_turbines.Inline = [2, 5, 8, 10];
row_turbines.Staggered = [2, 4, 7, 9];
row_pairs = [1, 2; 2, 3; 3, 4];
% To add cumulative comparisons, append [1,3; 1,4] above.

wavelengths_from_string = struct('LM2',2,'LM25',2.5, ...
    'LM3',3,'LM33',5/1.5,'LM4',4,'LM5',5);
forcing_frequencies = struct('LM2',2.2813,'LM25',2.0402, ...
    'LM3',1.8617,'LM33',1.7651,'LM4',1.6075,'LM5',1.4273);

DOFs = {'x_kal','y_kal','z_kal','roll_kal','pitch_kal','yaw_kal'};
DOF_names = {'Surge','Heave','Sway','Roll','Pitch','Yaw'};
sampling_frequency = 30;
psd_options.n_periods = 24;
psd_options.overlap = 0.5;
psd_options.detrend = 'linear';
psd_options.min_windows = 2;
time_options.require_time_vectors = true;
time_options.alignment_tolerance_samples = 0.01;
time_options.sample_interval_relative_tolerance = 0.01;

% Assumes regular row spacing and downstream-traveling waves.
% -1 means upstream-traveling waves. Oblique waves require a modified phase
% prediction using the wavevector dotted with the full separation vector.
wave_direction_sign = 1;
phase_msc_min = 0.5; % Display screen only; NOT a statistical threshold.
exclude_shortened_windows_from_plots = false;

bootstrap_options.enabled = true;
bootstrap_options.n_resamples = 500;
bootstrap_options.alpha = 0.05;
bootstrap_options.seed = 42;
% Segment blocks are max(ceil(K^(1/3)),ceil(window_length/hop)) long.
% CI is omitted if fewer than four such blocks fit in the segment record.

selected_DOFs = {'x_kal','y_kal','pitch_kal'};
tickFontSize = 8;
labelFontSize = 10;
plot_summary = true;        % One 2-by-3 figure PER arrangement.
plot_raw_phase = true;      % Measured phase + traveling-wave prediction.
show_phase_intervals = true;

% A single-condition spectral diagnostic retains low-frequency information.
plot_spectral_check = true;
check_spacing = 'SX45';
check_wave = 'LM4_AK12';
frequency_limit = 2.25; % f/f_wave in the diagnostic only.

save_results = false;
export_figures = false;
output_folder = fullfile(offshore_path, ...
    'Publishing/PowerMotion/Tracking/Results');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% IMPORT AND CHECK CONFIGURATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

assert(exist('cpsd','file') ~= 0 && exist('pwelch','file') ~= 0, ...
    'This script requires Signal Processing Toolbox.');
assert(sampling_frequency > 0 && psd_options.n_periods > 0);
assert(psd_options.overlap >= 0 && psd_options.overlap < 1);
assert(psd_options.min_windows >= 2);
assert(phase_msc_min >= 0 && phase_msc_min <= 1);
assert(ismember(wave_direction_sign,[-1,1]));
assert(bootstrap_options.alpha > 0 && bootstrap_options.alpha < 1);
assert(bootstrap_options.n_resamples >= 100);
assert(all(ismember(selected_DOFs,DOFs)));
assert(~isempty(selected_DOFs),'Select at least one DOF for plotting.');
assert(size(row_pairs,2) == 2 && all(row_pairs(:,2)>row_pairs(:,1)));
assert(all(row_pairs(:) == fix(row_pairs(:))) && all(row_pairs(:)>=1));

if ~exist('full_tracking','var') || ~isstruct(full_tracking)
    tracking_file = fullfile(offshore_path,'Tracking/Data/Matfiles/AllData', ...
        sprintf('OffshoreTracking_AllDataCombined_SavitskyGolay_Cutoff_%1.0f.mat', ...
        harmonic_cutoff));
    assert(isfile(tracking_file),'Tracking file not found: %s',tracking_file);
    fprintf('Loading tracking data...\n')
    loaded = load(tracking_file,'tracking');
    full_tracking = loaded.tracking;
    clear loaded
else
    fprintf('Using full_tracking already in the workspace.\n')
end

% Local stream preserves the user's global random-number state.
bootstrap_stream = RandStream('mt19937ar','Seed',bootstrap_options.seed);
paper_colors = struct('LM2',[1,190/255,11/255], ...
    'LM3',[251/255,86/255,7/255],'LM4',[1,0,110/255], ...
    'LM5',[131/255,56/255,236/255]);
colors = lines(numel(wavelengths));
for w = 1:numel(wavelengths)
    key = ['LM',num2str(wavelengths(w))];
    assert(isfield(forcing_frequencies,key),'Unknown wavelength: %s',key);
    assert(forcing_frequencies.(key)>0 && ...
        forcing_frequencies.(key)<sampling_frequency/2);
    if isfield(paper_colors,key), colors(w,:) = paper_colors.(key); end
end

catalog_records = {};
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    ids = row_turbines.(arrangement);
    assert(max(row_pairs(:))<=numel(ids),'Row index exceeds row_turbines.');
    assert(numel(unique(ids))==numel(ids) && all(ids>0 & ids==fix(ids)));
    for p = 1:size(row_pairs,1)
        r1 = row_pairs(p,1); r2 = row_pairs(p,2);
        catalog_records(end+1,:) = {string(arrangement), ...
            string(sprintf('R%d_R%d',r1,r2)),r1,r2,ids(r1),ids(r2)}; %#ok<SAGROW>
    end
end
row_pair_catalog = cell2table(catalog_records,'VariableNames', ...
    {'Arrangement','Pair','UpstreamRow','DownstreamRow', ...
    'UpstreamTurbine','DownstreamTurbine'});
disp(row_pair_catalog)

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COMPUTE INDIVIDUAL CASES / ROW PAIRS / DOFs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

interrow_spectra = struct;
records = {};
fprintf('\nComputing inter-row motion spectra and wave-frequency metrics...\n')
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking,arrangement), continue; end
    ids = row_turbines.(arrangement);
    for s = 1:numel(farm_spacings)
        sx_D = farm_spacings(s);
        spacing = sprintf('SX%d',round(10*sx_D));
        if ~isfield(full_tracking.(arrangement),spacing), continue; end
        for w = 1:numel(wavelengths)
            key = ['LM',num2str(wavelengths(w))];
            lambda_D = wavelengths_from_string.(key);
            fw = forcing_frequencies.(key);
            for st = 1:numel(wave_steepnesses)
                ak = wave_steepnesses(st);
                wave = sprintf('%s_AK%02d',key,round(100*ak));
                if ~isfield(full_tracking.(arrangement).(spacing),wave), continue; end
                case_data = full_tracking.(arrangement).(spacing).(wave);
                if ~isstruct(case_data) || isempty(case_data), continue; end
                n_accepted = 0;
                for p = 1:size(row_pairs,1)
                    r1 = row_pairs(p,1); r2 = row_pairs(p,2);
                    t1 = ids(r1); t2 = ids(r2);
                    pair = sprintf('R%d_R%d',r1,r2);
                    dx_D = (r2-r1)*sx_D;
                    dx_lambda = dx_D/lambda_D;
                    expected_phase = wave_direction_sign*2*pi*dx_lambda;
                    [time_ok,time_checked,time_reason,time_mismatch] = ...
                        check_pair_time(case_data,t1,t2,sampling_frequency,time_options);
                    for d = 1:numel(DOFs)
                        dof = DOFs{d};
                        x = []; y = [];
                        if t1<=numel(case_data) && isfield(case_data(t1),dof)
                            x = case_data(t1).(dof);
                        end
                        if t2<=numel(case_data) && isfield(case_data(t2),dof)
                            y = case_data(t2).(dof);
                        end
                        dof_time_ok = time_ok;
                        dof_time_reason = time_reason;
                        if time_ok && time_checked && ~isempty(x) && ~isempty(y) && ...
                                (numel(x)~=numel(case_data(t1).time) || ...
                                numel(y)~=numel(case_data(t2).time))
                            dof_time_ok = false;
                            dof_time_reason = "Signal length does not match its time vector";
                        end
                        if ~dof_time_ok, x = []; y = []; end
                        out = interrow_welch(x,y,sampling_frequency,fw, ...
                            psd_options,bootstrap_options,bootstrap_stream);
                        if ~dof_time_ok, out.reason = dof_time_reason; end
                        out.timebase_checked = time_checked;
                        out.timebase_accepted = dof_time_ok;
                        out.timebase_reason = dof_time_reason;
                        out.max_time_mismatch_s = time_mismatch;
                        residual = wrap_phase(out.wave_phase_rad-expected_phase);
                        show_phase = out.accepted && out.wave_msc>=phase_msc_min;
                        n_accepted = n_accepted+out.accepted;
                        out.expected_phase_rad = expected_phase;
                        out.expected_phase_wrapped_rad = wrap_phase(expected_phase);
                        out.wave_residual_rad = residual;
                        out.dx_D = dx_D; out.dx_lambda = dx_lambda;
                        out.phase_mask = show_phase;
                        interrow_spectra.(arrangement).(spacing).(wave).(pair).(dof) = out;
                        records(end+1,:) = {string(arrangement),string(spacing), ...
                            string(wave),string(key),sx_D,lambda_D,ak,fw, ...
                            string(pair),r1,r2,t1,t2,string(dof),dx_D,dx_lambda, ...
                            out.accepted,out.reason,out.n_total,out.n_used, ...
                            out.first_sample,out.last_sample,out.window_length, ...
                            out.n_windows,out.shortened_window,out.wave_msc, ...
                            rad2deg(out.wave_phase_rad),rad2deg(wrap_phase(expected_phase)), ...
                            rad2deg(residual),out.wave_phase_rad/(2*pi*fw), ...
                            wave_direction_sign*dx_lambda/fw,show_phase, ...
                            rad2deg(out.phase_ci_offset_rad(1)), ...
                            rad2deg(out.phase_ci_offset_rad(2)),out.bootstrap_block_segments, ...
                            time_checked,dof_time_ok,dof_time_reason,time_mismatch}; %#ok<SAGROW>
                    end
                end
                fprintf('%s %s %s: %d/%d accepted\n',arrangement,spacing,wave, ...
                    n_accepted,size(row_pairs,1)*numel(DOFs))
            end
        end
    end
end
assert(~isempty(records),'No matching cases found; check your options/data.');
interrow_results = cell2table(records,'VariableNames', ...
    {'Arrangement','Spacing','Wave','WavelengthKey','Sx_D','Lambda_D', ...
    'Steepness','WaveFrequency_Hz','Pair','UpstreamRow','DownstreamRow', ...
    'UpstreamTurbine','DownstreamTurbine','DOF','DeltaX_D','DeltaX_Lambda', ...
    'Accepted','Reason','Ntotal','Nused','FirstSample','LastSample', ...
    'WindowLength','Nwindows','ShortenedWindow','WaveMSC','PhaseLag_deg', ...
    'ExpectedPhase_deg','PhaseResidual_deg','EquivalentDelay_s', ...
    'ExpectedWaveDelay_s','PhaseMask','PhaseCIoffsetLow_deg', ...
    'PhaseCIoffsetHigh_deg','BootstrapBlockSegments','TimebaseChecked', ...
    'TimebaseAccepted','TimebaseReason','MaxTimeMismatch_s'});
assert(any(interrow_results.Accepted), ...
    'No usable pairs. Inspect interrow_results.Reason.');
fprintf('\nAccepted %d/%d; %d pass the MSC display screen of %.2f.\n', ...
    sum(interrow_results.Accepted),height(interrow_results), ...
    sum(interrow_results.PhaseMask),phase_msc_min)
fprintf('Phase is wrapped; EquivalentDelay_s is NOT a unique travel time.\n')

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTS: KEEP SPACING, WAVELENGTH, ROW PAIR, AND LAYOUT IDENTIFIABLE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% interrow_figures = struct;
% plot_table = interrow_results(interrow_results.Accepted,:);
% if exclude_shortened_windows_from_plots
%     plot_table = plot_table(~plot_table.ShortenedWindow,:);
% end
% markers = {'o','s','^','d','v','>'};
% for a = 1:numel(farm_arrangements)
%     arrangement = farm_arrangements{a};
%     T = plot_table(plot_table.Arrangement==string(arrangement),:);
%     if isempty(T), continue; end
%     for mode = 1:2w
%         if mode==1 && ~plot_summary, continue; end
%         if mode==2 && ~plot_raw_phase, continue; end
%         if mode==1, nr = 2; suffix = 'Summary'; else, nr = 1; suffix = 'RawPhase'; end
%         fig = figure('Color','white','Units','centimeters', ...
%             'Position',[5,5,16,4.7*nr+1.5]);
%         tile = tiledlayout(nr,numel(selected_DOFs), ...
%             'Padding','compact','TileSpacing','compact');
%         for rr = 1:nr
%             for d = 1:numel(selected_DOFs)
%                 ax = nexttile(tile); hold(ax,'on');
%                 Q = T(T.DOF==string(selected_DOFs{d}),:);
%                 for w = 1:numel(wavelengths)
%                     key = string(['LM',num2str(wavelengths(w))]);
%                     for p = 1:size(row_pairs,1)
%                         pair = string(sprintf('R%d_R%d',row_pairs(p,:)));
%                         U = Q(Q.WavelengthKey==key & Q.Pair==pair,:);
%                         if mode==1 && rr==1
%                             yy = U.WaveMSC;
%                         else
%                             U = U(U.PhaseMask,:);
%                             if mode==1, yy = U.PhaseResidual_deg; else, yy = U.PhaseLag_deg; end
%                         end
%                         marker = markers{1+mod(p-1,numel(markers))};
%                         plot(ax,U.DeltaX_Lambda,yy,'LineStyle','none', ...
%                             'Marker',marker,'MarkerSize',4,'Color',colors(w,:), ...
%                             'HandleVisibility','off');
%                         if show_phase_intervals && (mode==2 || rr==2)
%                             % CI offsets are unwrapped relative to each point.
%                             % Skip bars that cross the displayed +/-180 branch.
%                             lo = yy+U.PhaseCIoffsetLow_deg;
%                             hi = yy+U.PhaseCIoffsetHigh_deg;
%                             good = isfinite(lo) & isfinite(hi) & lo>=-180 & hi<=180;
%                             if any(good)
%                                 errorbar(ax,U.DeltaX_Lambda(good),yy(good), ...
%                                     max(0,-U.PhaseCIoffsetLow_deg(good)), ...
%                                     max(0,U.PhaseCIoffsetHigh_deg(good)), ...
%                                     'LineStyle','none','Marker','none','Color',colors(w,:), ...
%                                     'CapSize',2,'HandleVisibility','off');
%                             end
%                         end
%                     end
%                 end
%                 if mode==1 && rr==1
%                     ylim(ax,[0,1]); yticks(ax,0:0.25:1);
%                     yline(ax,phase_msc_min,':','Color',[.6,.6,.6], ...
%                         'HandleVisibility','off');
%                     if d==1, ylabel(ax,'Wave-frequency MSC','FontSize',labelFontSize); end
%                 else
%                     ylim(ax,[-180,180]); yticks(ax,-180:90:180);
%                     yline(ax,0,':','Color',[.7,.7,.7],'HandleVisibility','off');
%                     if mode==2
%                         xx = linspace(min(T.DeltaX_Lambda)-.03,max(T.DeltaX_Lambda)+.03,1600);
%                         yy = rad2deg(wrap_phase(wave_direction_sign*2*pi*xx));
%                         yy([false,abs(diff(yy))>180]) = nan;
%                         plot(ax,xx,yy,'k--','LineWidth',1,'HandleVisibility','off');
%                         if d==1, ylabel(ax,'Phase lag (deg)','FontSize',labelFontSize); end
%                     elseif d==1
%                         ylabel(ax,'Phase residual (deg)','FontSize',labelFontSize);
%                     end
%                 end
%                 xlim(ax,[max(0,min(T.DeltaX_Lambda)-.06),max(T.DeltaX_Lambda)+.06]);
%                 if rr==1
%                     title(ax,DOF_names{strcmp(DOFs,selected_DOFs{d})}, ...
%                         'FontSize',labelFontSize);
%                 end
%                 set(ax,'FontSize',tickFontSize,'Box','on');
%                 if rr==1 && d==1
%                     first_ax = ax;
%                     lh = gobjects(1,numel(wavelengths)+size(row_pairs,1));
%                     ll = cell(size(lh));
%                     for w = 1:numel(wavelengths)
%                         key = ['LM',num2str(wavelengths(w))];
%                         lh(w) = plot(ax,nan,nan,'-','Color',colors(w,:),'LineWidth',1.5);
%                         ll{w} = sprintf('\\lambda/D = %g',wavelengths_from_string.(key));
%                     end
%                     for p = 1:size(row_pairs,1)
%                         lh(numel(wavelengths)+p) = plot(ax,nan,nan, ...
%                             markers{1+mod(p-1,numel(markers))},'Color',[.2,.2,.2]);
%                         ll{numel(wavelengths)+p} = sprintf('Rows %d-%d',row_pairs(p,:));
%                     end
%                 end
%             end
%         end
%         leg = legend(first_ax,lh,ll,'Orientation','horizontal','Box','off', ...
%             'FontSize',tickFontSize,'NumColumns',numel(wavelengths));
%         leg.Layout.Tile = 'north';
%         xlabel(tile,'$\Delta x/\lambda$','Interpreter','latex','FontSize',labelFontSize);
%         title(tile,arrangement,'FontSize',labelFontSize);
%         interrow_figures.([arrangement,'_',suffix]) = fig;
%     end
% end
% 
% if plot_spectral_check
%     for a = 1:numel(farm_arrangements)
%         arrangement = farm_arrangements{a};
%         if ~isfield(interrow_spectra,arrangement) || ...
%                 ~isfield(interrow_spectra.(arrangement),check_spacing) || ...
%                 ~isfield(interrow_spectra.(arrangement).(check_spacing),check_wave)
%             fprintf('Spectral check skipped: %s %s %s unavailable.\n', ...
%                 arrangement,check_spacing,check_wave); continue
%         end
%         fig = figure('Color','white','Units','centimeters','Position',[5,5,16,10]);
%         tile = tiledlayout(2,numel(selected_DOFs),'Padding','compact','TileSpacing','compact');
%         pair_colors = lines(size(row_pairs,1));
%         for rr = 1:2
%             for d = 1:numel(selected_DOFs)
%                 ax = nexttile(tile); hold(ax,'on');
%                 for p = 1:size(row_pairs,1)
%                     pair = sprintf('R%d_R%d',row_pairs(p,:));
%                     out = interrow_spectra.(arrangement).(check_spacing).(check_wave).(pair).(selected_DOFs{d});
%                     if ~out.accepted, continue; end
%                     if exclude_shortened_windows_from_plots && out.shortened_window, continue; end
%                     if rr==1
%                         yy = out.MSC;
%                     else
%                         yy = rad2deg(out.phase_rad);
%                         yy(out.MSC<phase_msc_min) = nan;
%                         yy([false;abs(diff(yy))>180]) = nan;
%                     end
%                     plot(ax,out.f_norm,yy,'Color',pair_colors(p,:), ...
%                         'LineWidth',1,'DisplayName',sprintf('Rows %d-%d',row_pairs(p,:)));
%                     if rr==1
%                         plot(ax,1,out.wave_msc,'o','Color',pair_colors(p,:), ...
%                             'MarkerSize',4,'HandleVisibility','off');
%                     end
%                 end
%                 xline(ax,1,':k','HandleVisibility','off');
%                 xlim(ax,[0,frequency_limit]);
%                 if rr==1
%                     ylim(ax,[0,1]);
%                     title(ax,DOF_names{strcmp(DOFs,selected_DOFs{d})},'FontSize',labelFontSize);
%                     if d==1
%                         ylabel(ax,'MSC','FontSize',labelFontSize);
%                         legend(ax,'Location','best','Box','off','FontSize',tickFontSize);
%                     end
%                 else
%                     ylim(ax,[-180,180]); yticks(ax,-180:90:180);
%                     if d==1, ylabel(ax,'Phase lag (deg)','FontSize',labelFontSize); end
%                 end
%                 set(ax,'FontSize',tickFontSize,'Box','on');
%             end
%         end
%         xlabel(tile,'$f/f_{wave}$','Interpreter','latex','FontSize',labelFontSize);
%         title(tile,sprintf('%s %s %s',arrangement,check_spacing,check_wave), ...
%             'Interpreter','none','FontSize',labelFontSize);
%         interrow_figures.([arrangement,'_SpectralCheck']) = fig;
%     end
% end

assert(exist('interrow_results','var')==1 && istable(interrow_results), ...
    'First run the inter-row analysis to create interrow_results.');

phase_plot_DOFs = {'x_kal','y_kal','z_kal', ...
    'roll_kal','pitch_kal','yaw_kal'};
phase_plot_names = {'Surge','Heave','Sway','Roll','Pitch','Yaw'};
phase_plot_layouts = {'Inline','Staggered'};
phase_plot_msc_min = 0.5; % Practical display screen, not a significance test.
phase_plot_wave_direction = 1; % +1 = downstream-traveling waves.
phase_plot_markers = {'o','s','^','d','v','>'};
phase_plot_marker_size = 30; % Scatter area, points squared.
phase_plot_tick_size = 8;
phase_plot_label_size = 10;

% Keep your established wavelength colors.
phase_plot_palette = [2,1,190/255,11/255; ...
    3,251/255,86/255,7/255; ...
    4,1,0,110/255; 5,131/255,56/255,236/255];
phase_plot_lambda = unique(interrow_results.Lambda_D);
phase_plot_ak = unique(interrow_results.Steepness);
phase_plot_pairs = unique([interrow_results.UpstreamRow, ...
    interrow_results.DownstreamRow],'rows');
phase_plot_colors = lines(numel(phase_plot_lambda));
phase_plot_opacity = linspace(0.4,1,numel(phase_plot_ak));
for w = 1:numel(phase_plot_lambda)
    ix = find(abs(phase_plot_palette(:,1)-phase_plot_lambda(w))<1e-10,1);
    if ~isempty(ix), phase_plot_colors(w,:) = phase_plot_palette(ix,2:4); end
end

% Shared horizontal limits for both layouts and all DOFs.
phase_plot_available = interrow_results(interrow_results.Accepted & ...
    isfinite(interrow_results.DeltaX_Lambda),:);
assert(~isempty(phase_plot_available),'No accepted inter-row results.');
phase_plot_xlim = [max(0,min(phase_plot_available.DeltaX_Lambda)-0.06), ...
    max(phase_plot_available.DeltaX_Lambda)+0.06];
phase_plot_x = linspace(phase_plot_xlim(1),phase_plot_xlim(2),2000);
phase_plot_reference = rad2deg(angle(exp(1i*phase_plot_wave_direction* ...
    2*pi*phase_plot_x)));
phase_plot_reference([false,abs(diff(phase_plot_reference))>180]) = nan;


clc; close all
phase_all_dofs_figures = struct;
for a = 1:numel(phase_plot_layouts)
    arrangement = phase_plot_layouts{a};
    phase_plot_cases = interrow_results(interrow_results.Accepted & ...
        interrow_results.Arrangement==string(arrangement) & ...
        interrow_results.WaveMSC>=phase_plot_msc_min & ...
        isfinite(interrow_results.PhaseLag_deg),:);

    fig = figure('Color','white','Units','centimeters', ...
        'Position',[5,5,16,12]);
    tiles = tiledlayout(2,3,'Padding','compact','TileSpacing','compact');
    for d = 1:numel(phase_plot_DOFs)
        ax = nexttile(tiles); hold(ax,'on');
        plot(ax,phase_plot_x,phase_plot_reference,'k--','LineWidth',1, ...
            'HandleVisibility','off');
        yline(ax,0,':','Color',[0.75,0.75,0.75],'HandleVisibility','off');
        Q = phase_plot_cases(phase_plot_cases.DOF==string(phase_plot_DOFs{d}),:);
        for w = 1:numel(phase_plot_lambda)
            for p = 1:size(phase_plot_pairs,1)
                for st = 1:numel(phase_plot_ak)
                    take = abs(Q.Lambda_D-phase_plot_lambda(w))<1e-10 & ...
                        Q.UpstreamRow==phase_plot_pairs(p,1) & ...
                        Q.DownstreamRow==phase_plot_pairs(p,2) & ...
                        abs(Q.Steepness-phase_plot_ak(st))<1e-10;
                    if ~any(take), continue; end
                    scatter(ax,Q.DeltaX_Lambda(take),Q.PhaseLag_deg(take), ...
                        phase_plot_marker_size,phase_plot_colors(w,:), ...
                        phase_plot_markers{1+mod(p-1,numel(phase_plot_markers))}, ...
                        'filled', ...
                        'MarkerFaceColor', phase_plot_colors(w,:), ...
                        'MarkerEdgeAlpha',phase_plot_opacity(st), ...
                        'LineWidth',1,'HandleVisibility','off');
                end
            end
        end
        xlim(ax,phase_plot_xlim); ylim(ax,[-180,180]); yticks(ax,-180:90:180);
        set(ax,'FontSize',phase_plot_tick_size,'Box','on');
        title(ax,phase_plot_names{d},'FontSize',phase_plot_label_size);
        if isempty(Q)
            text(ax,0.5,0.5,'No cases pass MSC screen','Units','normalized', ...
                'HorizontalAlignment','center','FontSize',phase_plot_tick_size);
        end

        % All dummy handles live on one axes for a common legend.
        if d==1
            legend_ax = ax;
            handles = gobjects(0); labels = {};
            for w = 1:numel(phase_plot_lambda)
                handles(end+1) = plot(ax,nan,nan,'-', ...
                    'Color',phase_plot_colors(w,:),'LineWidth',1.5);
                labels{end+1} = sprintf('\\lambda/D = %g',phase_plot_lambda(w));
            end
            for p = 1:size(phase_plot_pairs,1)
                handles(end+1) = scatter(ax,nan,nan,phase_plot_marker_size, ...
                    [0.2,0.2,0.2], ...
                    phase_plot_markers{1+mod(p-1,numel(phase_plot_markers))}, ...
                    'MarkerFaceColor','none','LineWidth',1);
                labels{end+1} = sprintf('Rows %d-%d',phase_plot_pairs(p,:));
            end
            for st = 1:numel(phase_plot_ak)
                handles(end+1) = scatter(ax,nan,nan,phase_plot_marker_size, ...
                    [0,0,0],'o','MarkerFaceColor','none','LineWidth',1, ...
                    'MarkerEdgeAlpha',phase_plot_opacity(st));
                labels{end+1} = sprintf('ak = %.2f',phase_plot_ak(st));
            end
        end
    end
    leg = legend(legend_ax,handles,labels,'Interpreter','tex', ...
        'Orientation','horizontal','NumColumns',4,'Box','off', ...
        'FontSize',phase_plot_tick_size);
    leg.Layout.Tile = 'north';
    xlabel(tiles,'$\Delta x/\lambda$','Interpreter','latex', ...
        'FontSize',phase_plot_label_size);
    ylabel(tiles,'Phase lag (deg)','FontSize',phase_plot_label_size);
    title(tiles,arrangement,'FontSize',phase_plot_label_size);
    phase_all_dofs_figures.(arrangement) = fig;
end


%% My Plot for the paper

% Shared horizontal limits for both layouts and all DOFs.
phase_plot_available = interrow_results(interrow_results.Accepted & ...
    isfinite(interrow_results.DeltaX_Lambda),:);
assert(~isempty(phase_plot_available),'No accepted inter-row results.');
phase_plot_xlim = [max(0,min(phase_plot_available.DeltaX_Lambda)-0.06), ...
    max(phase_plot_available.DeltaX_Lambda)+0.06];
phase_plot_x = linspace(phase_plot_xlim(1),phase_plot_xlim(2),2000);
phase_plot_reference = rad2deg(angle(exp(1i*phase_plot_wave_direction* ...
    2*pi*phase_plot_x)));
phase_plot_reference([false,abs(diff(phase_plot_reference))>180]) = nan;

clear h

tickFontSize = 8;
labelFontSize = 10;

phase_plot_DOFs = {'x_kal', 'y_kal', 'pitch_kal', 'yaw_kal'};
phase_plot_titles = {'Surge', 'Heave', 'Pitch', 'Yaw'};

phase_plot_marker_size = 20;


clc; close all
fig = figure('color', 'white', 'units', 'centimeters', 'position', [10, 10, 16, 6]);
tile = tiledlayout(2, length(phase_plot_DOFs), 'padding', 'tight', 'tilespacing', 'tight');

c = 1;
for a = 1:numel(phase_plot_layouts)
    arrangement = phase_plot_layouts{a};
    phase_plot_cases = interrow_results(interrow_results.Accepted & ...
        interrow_results.Arrangement==string(arrangement) & ...
        interrow_results.WaveMSC>=phase_plot_msc_min & ...
        isfinite(interrow_results.PhaseLag_deg),:);

    for d = 1:numel(phase_plot_DOFs)
        h(c) = nexttile; 
        set(h(c), 'FontSize', tickFontSize)
        set(h(c), 'TickLabelInterpreter', 'latex');
        hold(h(c),'on');
        plot(phase_plot_x, phase_plot_reference, 'k--', 'LineWidth', 1, 'HandleVisibility','off');

        yline(0,':','Color', 'black','HandleVisibility','off', 'layer', 'bottom');
        Q = phase_plot_cases(phase_plot_cases.DOF==string(phase_plot_DOFs{d}),:);
        for w = 1:numel(phase_plot_lambda)
            for p = 1:size(phase_plot_pairs,1)
                for st = 1:numel(phase_plot_ak)
                    take = abs(Q.Lambda_D-phase_plot_lambda(w))<1e-10 & ...
                        Q.UpstreamRow==phase_plot_pairs(p,1) & ...
                        Q.DownstreamRow==phase_plot_pairs(p,2) & ...
                        abs(Q.Steepness-phase_plot_ak(st))<1e-10;
                    if ~any(take), continue; end
                    scatter(Q.DeltaX_Lambda(take),Q.PhaseLag_deg(take), ...
                        phase_plot_marker_size,phase_plot_colors(w,:), ...
                        phase_plot_markers{1+mod(p-1,numel(phase_plot_markers))}, ...
                        'filled', ...
                        'MarkerFaceColor', phase_plot_colors(w,:), ...
                        'MarkerEdgeAlpha', phase_plot_opacity(st), ...
                        'MarkerFaceAlpha', phase_plot_opacity(st), ...
                        'LineWidth', 1, 'HandleVisibility','off');
                end
            end
        end
        hold(h(c),'off');
        box on
        ylim([-180, 180])
        xlim([0.5, 2.75])

        if c < 5
            xticklabels({})
            title(phase_plot_titles(d), 'fontsize', labelFontSize, 'interpreter', 'latex')
        end

        if ~ismember(c, [1,5])
            yticklabels({})
        else
            ylabel(arrangement, 'fontsize', labelFontSize, 'interpreter', 'latex')
        end
        c = c + 1;
    end
end

% Legend
hold on

% Wavelength colors
for w = 1:length(wavelengths)
    label = sprintf('$\\lambda = %1.0fD$', wavelengths(w));

    plot(nan, nan, 'linewidth', 2, ...
         'linestyle', '-', ...
         'color',  phase_plot_colors(w,:), ...
         'DisplayName', label)
end

plot(nan, nan, 'color', 'white', 'displayname', ' ')

% Marker shape for rows
for p = 1:size(phase_plot_pairs,1)
    scatter(nan,nan,phase_plot_marker_size, [0,0,0], ...
        phase_plot_markers{1+mod(p-1,numel(phase_plot_markers))}, ...
        'MarkerFaceColor','none','LineWidth',1.5, 'displayname', sprintf('Rows %d-%d',phase_plot_pairs(p,:)));
end

plot(nan, nan, 'color', 'white', 'displayname', ' ')

% Transparency for steepness
for st = 1:numel(phase_plot_ak)
    tmp_color = [0,0,0];
    scatter(nan,nan,phase_plot_marker_size, ...
        tmp_color,'o','MarkerFaceColor',tmp_color,'LineWidth',1, ...
        'MarkerEdgeAlpha',phase_plot_opacity(st), ...
        'MarkerFaceAlpha', phase_plot_opacity(st), ...
        'displayname', sprintf('ak = %.2f',phase_plot_ak(st)));
end

hold off

leg = legend('box', 'off', 'interpreter', 'latex', 'fontsize', tickFontSize, 'orientation', 'vertical');
leg.IconColumnWidth = 15;
leg.Layout.Tile = 'east';

linkaxes(h, 'xy')
xlabel(tile,'$S_{x} \mathbin{/} \lambda$','Interpreter','latex','FontSize',labelFontSize);
% ylabel(tile,'Phase lag [$\circ$]','Interpreter','latex','FontSize',labelFontSize);
ylabel(tile,'Phase lag [Degrees]','Interpreter','latex','FontSize',labelFontSize);


% Save figure
% figure_folder = '/Users/zeinsadek/Desktop/Experiments/Offshore/Publishing/PowerMotion/Tracking/Results';
% filename = 'Offshore_PowerMotion_Tracking_Row2RowPhaseLag.pdf';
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
%     save(fullfile(output_folder,'OffshoreTurbines_MotionMSC_InterRow.mat'), ...
%         'interrow_results','interrow_spectra','row_pair_catalog', ...
%         'row_turbines','row_pairs','DOFs','DOF_names','farm_arrangements', ...
%         'farm_spacings','wavelengths','wave_steepnesses', ...
%         'forcing_frequencies','wavelengths_from_string','sampling_frequency', ...
%         'psd_options','bootstrap_options','time_options','phase_msc_min','wave_direction_sign', ...
%         'harmonic_cutoff','exclude_shortened_windows_from_plots','-v7.3');
%     writetable(interrow_results,fullfile(output_folder,'OffshoreTurbines_MotionMSC_InterRow.csv'));
% end
% if export_figures
%     names = fieldnames(interrow_figures);
%     for k = 1:numel(names)
%         exportgraphics(interrow_figures.(names{k}),fullfile(output_folder, ...
%             ['OffshoreTurbines_InterRow_',names{k},'.pdf']),'ContentType','vector');
%     end
% end
% fprintf('\nComplete: interrow_results contains scalar metrics and QC.\n')
% fprintf('Full spectra: interrow_spectra.<layout>.<spacing>.<wave>.<row pair>.<DOF>\n')

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function out = interrow_welch(x,y,fs,fw,options,boot,stream)
    out = struct('accepted',false,'reason',"",'f',[],'f_norm',[], ...
        'Pxx',[],'Pyy',[],'Pxy',[],'coherency',[],'MSC',[],'phase_rad',[], ...
        'wave_msc',nan,'wave_phase_rad',nan,'wave_coherency',nan, ...
        'phase_ci_offset_rad',[nan,nan],'bootstrap_block_segments',nan, ...
        'n_total',0,'n_used',0,'first_sample',nan,'last_sample',nan, ...
        'window_length',nan,'n_windows',0,'shortened_window',false);
    if ~isnumeric(x) || ~isnumeric(y) || ~isreal(x) || ~isreal(y) || ...
            isempty(x) || isempty(y) || ~isvector(x) || ~isvector(y)
        out.reason = "Missing or malformed signal"; return
    end
    out.n_total = numel(x);
    if numel(x)~=numel(y)
        out.reason = "Unequal lengths; verify synchronization"; return
    end
    x = double(x(:)); y = double(y(:));
    edges = diff([false;isfinite(x) & isfinite(y);false]);
    starts = find(edges==1); stops = find(edges==-1)-1;
    if isempty(starts), out.reason = "No jointly finite samples"; return; end
    [~,k] = max(stops-starts+1);
    out.first_sample = starts(k); out.last_sample = stops(k);
    x = x(starts(k):stops(k)); y = y(starts(k):stops(k));
    N = numel(x); out.n_used = N;
    L = round(options.n_periods*fs/fw);
    if L>N, L = floor(N/4); out.shortened_window = true; end
    out.window_length = L;
    if L<4, out.reason = "Too few common samples"; return; end
    noverlap = round(options.overlap*L); hop = L-noverlap;
    K = 1+floor((N-L)/hop); out.n_windows = K;
    if K<options.min_windows
        out.reason = "Too few Welch windows"; return
    end
    nx = norm(x); ny = norm(y);
    switch options.detrend
        case 'linear'
            x = detrend(x,'linear'); y = detrend(y,'linear');
        case 'constant'
            x = detrend(x,'constant'); y = detrend(y,'constant');
        case 'none'
        otherwise
            error('Unknown detrend option: %s',options.detrend)
    end
    if norm(x)<=100*eps*max(nx,realmin) || norm(y)<=100*eps*max(ny,realmin)
        out.reason = "Zero or negligible detrended signal"; return
    end
    win = hamming(L);
    [Pxx,f] = pwelch(x,win,noverlap,[],fs);
    [Pyy,~] = pwelch(y,win,noverlap,[],fs);
    [Pxy,~] = cpsd(x,y,win,noverlap,[],fs);
    C = Pxy./sqrt(Pxx.*Pyy);
    good = isfinite(C) & Pxx>0 & Pyy>0;
    C(~good) = nan;
    if ~any(good), out.reason = "No defined coherence bins"; return; end
    out.f = f; out.f_norm = f/fw;
    out.Pxx = Pxx; out.Pyy = Pyy; out.Pxy = Pxy;
    out.coherency = C; out.MSC = min(1,max(0,abs(C).^2));
    out.MSC(~good) = nan; out.phase_rad = angle(C);

    % Direct DFT at fw for every identical Welch segment. Normalization by
    % window energy cancels in normalized cross spectra/coherence.
    kernel = win.*exp(-1i*2*pi*fw*(0:L-1)'/fs);
    X = complex(zeros(K,1)); Y = X;
    for k = 1:K
        ix = (k-1)*hop+(1:L);
        X(k) = sum(x(ix).*kernel);
        Y(k) = sum(y(ix).*kernel);
    end
    cross = X.*conj(Y);
    den = sqrt(mean(abs(X).^2)*mean(abs(Y).^2));
    if ~isfinite(den) || den<=0
        out.reason = "Undefined forcing-frequency spectrum"; return
    end
    out.wave_coherency = mean(cross)/den;
    out.wave_msc = min(1,max(0,abs(out.wave_coherency)^2));
    if abs(out.wave_coherency)>0
        out.wave_phase_rad = angle(out.wave_coherency);
    end
    out.accepted = true; out.reason = "Accepted";
    if ~boot.enabled || ~isfinite(out.wave_phase_rad), return; end

    % Paired moving-block resampling retains adjacent Welch contributions.
    % K^(1/3) allows dependence beyond immediate overlapping windows.
    % Longer dependence requires longer blocks; these CIs are approximate.
    block = max(ceil(K^(1/3)),ceil(L/hop));
    out.bootstrap_block_segments = block;
    if K<4*block, return; end
    nblocks = ceil(K/block);
    phase_boot = nan(boot.n_resamples,1);
    for b = 1:boot.n_resamples
        begin = randi(stream,K-block+1,nblocks,1);
        ix = reshape((begin+(0:block-1)).',[],1);
        ix = ix(1:K);
        gb = mean(cross(ix));
        if abs(gb)>0, phase_boot(b) = angle(gb); end
    end
    delta = wrap_phase(phase_boot-out.wave_phase_rad);
    out.phase_ci_offset_rad = local_quantile(delta,[boot.alpha/2,1-boot.alpha/2]);
end

function [ok,checked,reason,mismatch] = check_pair_time(data,t1,t2,fs,opt)
    ok = false; checked = false; mismatch = nan;
    reason = "Missing turbine or time vector";
    if max(t1,t2)>numel(data), return; end
    if ~isfield(data,'time') || isempty(data(t1).time) || isempty(data(t2).time)
        if ~opt.require_time_vectors
            ok = true; reason = "Time vectors absent; synchronization assumed";
        end
        return
    end
    checked = true;
    a = data(t1).time; b = data(t2).time;
    if ~isnumeric(a) || ~isnumeric(b) || ~isreal(a) || ~isreal(b) || ...
            ~isvector(a) || ~isvector(b) || numel(a)~=numel(b) || numel(a)<2
        reason = "Malformed or unequal time vectors"; return
    end
    a = double(a(:)); b = double(b(:));
    if any(~isfinite(a)) || any(~isfinite(b))
        reason = "Nonfinite time vector"; return
    end
    mismatch = max(abs(a-b));
    if mismatch>opt.alignment_tolerance_samples/fs
        reason = "Time vectors are not aligned"; return
    end
    if any(abs(diff(a)-1/fs)>opt.sample_interval_relative_tolerance/fs) || ...
            any(abs(diff(b)-1/fs)>opt.sample_interval_relative_tolerance/fs)
        reason = "Sampling interval differs from configured fs or is irregular"; return
    end
    ok = true; reason = "Aligned regular time vectors";
end

function y = wrap_phase(x)
    y = angle(exp(1i*x));
end

function q = local_quantile(x,prob)
% No Statistics Toolbox required.
    x = sort(x(isfinite(x))); q = nan(size(prob));
    if isempty(x), return; end
    for k = 1:numel(prob)
        rank = 1+(numel(x)-1)*prob(k);
        lo = floor(rank); hi = ceil(rank);
        q(k) = x(lo)+(rank-lo)*(x(hi)-x(lo));
    end
end

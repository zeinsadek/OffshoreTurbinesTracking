%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OFFSHORE TURBINES: WITHIN-ROW MOTION SYNCHRONIZATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run directly. Reuses full_tracking, otherwise loads your tracking MAT file.
% Requires Signal Processing Toolbox. Computes ALL SIX DOFs and ALL unique
% turbine pairs WITHIN each physical row, separately at f/fw = 0.5 and 1.
%
% Positive phase = Turbine2 lags Turbine1. IDs are ordered as listed below.
% Row members must be verified against your layout; local pair numbers in
% legends refer to positions in those lists, not global turbine IDs.
%
% EXACT-frequency Fourier coefficients use identical 24-primary-wave-period
% Hamming segments, 50% overlap, and one linear detrend of the common valid
% record, matching your inter-row analysis. No nearest-peak selection.
%
% Distinct metrics:
% MSC: magnitude-squared coherence using averaged cross/auto spectra.
% CrossPhase_deg: angle(mean(X.*conj(Y))); same phase as your inter-row code.
% R1: abs(mean(exp(1i*delta))); directional phase concentration across windows.
% R2: abs(mean(exp(2i*delta))); axial phase concentration across windows.
% Axis_deg: 0.5*angle(mean(exp(2i*delta))), defined modulo 180 deg.
% R1/R2 are NOT MSC. R2 high alone does NOT establish 0/180-degree states.
% MeanPhase_deg uses UNIT phasors; it can differ from amplitude-weighted
% CrossPhase_deg. Both are retained explicitly.
%
% The phase-amplitude screen only omits near-zero Fourier amplitudes relative
% to each signal's own RMS coefficient at that frequency. It is NOT a noise
% floor or significance test. R1/R2 plots deliberately do NOT require high
% MSC: applying that screen would hide some opposing-phase distributions.
%
% Pattern labels and 30-degree bins are EXPLORATORY, not statistical tests,
% proof of stable attractors, or a prescription for correcting yaw signs.
% Windows overlap and are not independent. AdjacentStateChanges counts changes
% between labeled neighboring windows, NOT independently resolved switches or
% dwell times. A 24-wave-period window smooths faster phase dynamics.
%
% Pairwise symmetric/antisymmetric projections use (X+Y)/sqrt(2) and
% (X-Y)/sqrt(2), preserving signal units and amplitude differences. These are
% two-turbine projections, not a full three-turbine row-mode decomposition.
%
% Outputs:
% withinrow_results: long table, one row per case/pair/DOF/frequency, incl. QC.
% withinrow_details{ResultID}: Fourier coefficients and window phases/masks.
% withinrow_summary: descriptive counts by layout, row, DOF and frequency.
% withinrow_pair_catalog: explicit global IDs and local pair labels.
% withinrow_figures: phase, R1/R2, and example figure handles.
% withinrow_example: summary rows for the selected detailed example.
%
% Default figures: yaw phase and R1/R2, each at 0.5 and 1 (four figures),
% plus one selected-case spectral/window-phase diagnostic. No error bars,
% sign flips, case averaging, or phase-branch corrections are applied.

close all; clc; clear

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

offshore_path = "/Users/zeinsadek/Desktop/Experiments/Offshore";
harmonic_cutoff = 5;
farm_arrangements = {'Inline','Staggered'};
farm_spacings = [5,4.5,4,3.5,3];
wavelengths = [2,3,4,5]; % Add 25 and 33 for SX50-only cases.
wave_steepnesses = [0.06,0.09,0.12];

% Physical row membership, not one representative turbine per row.
row_members.Inline = {[1,2,3],[4,5,6],[7,8,9],[10,11,12]};
row_members.Staggered = {[1,2,3],[4,5],[6,7,8],[9,10]};

wavelengths_from_string = struct('LM2',2,'LM25',2.5, ...
    'LM3',3,'LM33',5/1.5,'LM4',4,'LM5',5);
forcing_frequencies = struct('LM2',2.2813,'LM25',2.0402, ...
    'LM3',1.8617,'LM33',1.7651,'LM4',1.6075,'LM5',1.4273);
DOFs = {'x_kal','y_kal','z_kal','roll_kal','pitch_kal','yaw_kal'};
DOF_names = {'Surge','Heave','Sway','Roll','Pitch','Yaw'};
frequency_ratios = [0.5,1];
sampling_frequency = 30;
welch_options.n_periods = 24;
welch_options.overlap = 0.5;
welch_options.detrend = 'linear';
welch_options.min_windows = 2;
time_options.require_time_vectors = true;
time_options.alignment_tolerance_samples = 0.01;
time_options.sample_interval_relative_tolerance = 0.01;

phase_options.amplitude_fraction = 0.1; % Fraction of own RMS Fourier amplitude.
phase_options.min_windows = 8;         % For R1/R2 screening labels.
phase_options.min_cycles_per_window = 4;
phase_options.angle_tolerance_deg = 30;
phase_options.R1_high = 0.8;
phase_options.R2_high = 0.75;
phase_options.min_state_fraction = 0.15; % Both 0 and 180 bins for a candidate.

phase_msc_min = 0.5; % Applies to average-phase plots ONLY; not R1/R2 plots.
exclude_shortened_windows_from_plots = false;
selected_DOFs = {'yaw_kal'}; % e.g. {'yaw_kal','roll_kal'} or DOFs for all six.
plot_frequency_ratios = [0.5,1];
plot_phase_overview = true;
plot_concentration_overview = true;
plot_example = true;
example_arrangement = 'Staggered';
example_spacing = 'SX45';
example_wave = 'LM4_AK12';
example_row = 2;
example_turbines = [4,5];
example_DOF = 'yaw_kal';

marker_size = 24;
filled_markers = true;
steepness_opacity = linspace(0.4,1,numel(wave_steepnesses));
tickFontSize = 8;
labelFontSize = 10;
save_results = false;
export_figures = false;
output_folder = fullfile(offshore_path,'Publishing/PowerMotion/Tracking/Results');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% VALIDATE, LOAD, AND BUILD THE PAIR CATALOG
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

assert(exist('hamming','file')~=0 && exist('pwelch','file')~=0 && ...
    exist('mscohere','file')~=0,'Requires Signal Processing Toolbox.');
assert(isrow(frequency_ratios) && all(frequency_ratios>0) && ...
    numel(unique(frequency_ratios))==numel(frequency_ratios));
assert(all(ismember(plot_frequency_ratios,frequency_ratios)));
assert(~isempty(selected_DOFs) && all(ismember(selected_DOFs,DOFs)));
assert(sampling_frequency>0 && welch_options.n_periods>0);
assert(welch_options.overlap>=0 && welch_options.overlap<1 && welch_options.min_windows>=2);
assert(phase_options.amplitude_fraction>=0 && phase_options.amplitude_fraction<1);
assert(phase_options.min_windows>=2 && phase_options.min_cycles_per_window>0);
assert(phase_options.angle_tolerance_deg>0 && phase_options.angle_tolerance_deg<90);
assert(phase_options.R1_high>0 && phase_options.R1_high<=1 && ...
    phase_options.R2_high>0 && phase_options.R2_high<=1);
assert(phase_options.min_state_fraction>0 && phase_options.min_state_fraction<0.5);
assert(phase_msc_min>=0 && phase_msc_min<=1);
assert(numel(steepness_opacity)==numel(wave_steepnesses) && ...
    all(steepness_opacity>=0 & steepness_opacity<=1));

if ~exist('full_tracking','var') || ~isstruct(full_tracking)
    tracking_file = fullfile(offshore_path,'Tracking/Data/Matfiles/AllData', ...
        sprintf('OffshoreTracking_AllDataCombined_SavitskyGolay_Cutoff_%1.0f.mat',harmonic_cutoff));
    assert(isfile(tracking_file),'Tracking file not found: %s',tracking_file);
    fprintf('Loading tracking data...\n')
    loaded = load(tracking_file,'tracking'); full_tracking = loaded.tracking;
    clear loaded
else
    fprintf('Using full_tracking already in the workspace.\n')
end

catalog = {}; local_pair_keys = {}; local_pair_labels = {}; nrows = 0;
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a}; members = row_members.(arrangement);
    nrows = max(nrows,numel(members)); all_ids = [members{:}];
    assert(numel(unique(all_ids))==numel(all_ids) && all(all_ids>=1 & all_ids==fix(all_ids)), ...
        'Turbine IDs must be unique across the listed physical rows.');
    for r = 1:numel(members)
        ids = members{r}; assert(numel(ids)>=2,'Each physical row needs at least two turbines.');
        ij = nchoosek(1:numel(ids),2);
        for p = 1:size(ij,1)
            local_key = sprintf('L%d_L%d',ij(p,:));
            if ~ismember(local_key,local_pair_keys)
                local_pair_keys{end+1} = local_key; %#ok<SAGROW>
                local_pair_labels{end+1} = sprintf('Local %d-%d',ij(p,:)); %#ok<SAGROW>
            end
            catalog(end+1,:) = {string(arrangement),r,string(sprintf('T%d_T%d',ids(ij(p,:)))), ...
                ids(ij(p,1)),ids(ij(p,2)),ij(p,1),ij(p,2),string(local_key)}; %#ok<SAGROW>
        end
    end
end
withinrow_pair_catalog = cell2table(catalog,'VariableNames', ...
    {'Arrangement','RowNumber','Pair','Turbine1','Turbine2','Local1','Local2','LocalPair'});
disp(withinrow_pair_catalog)
for w = 1:numel(wavelengths)
    key = ['LM',num2str(wavelengths(w))];
    assert(isfield(forcing_frequencies,key) && isfield(wavelengths_from_string,key), ...
        'Unknown wavelength: %s',key);
    assert(forcing_frequencies.(key)>0 && ...
        max(frequency_ratios)*forcing_frequencies.(key)<sampling_frequency/2);
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COMPUTE EVERY WITHIN-ROW PAIR AND KEEP THE WINDOW-LEVEL INFORMATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

withinrow_details = {}; records = {}; result_id = 0;
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking,arrangement), continue; end
    pairs = withinrow_pair_catalog(withinrow_pair_catalog.Arrangement==string(arrangement),:);
    for s = 1:numel(farm_spacings)
        sx_D = farm_spacings(s); spacing = sprintf('SX%d',round(10*sx_D));
        if ~isfield(full_tracking.(arrangement),spacing), continue; end
        for w = 1:numel(wavelengths)
            key = ['LM',num2str(wavelengths(w))];
            lambda_D = wavelengths_from_string.(key); fw = forcing_frequencies.(key);
            for st = 1:numel(wave_steepnesses)
                ak = wave_steepnesses(st); wave = sprintf('%s_AK%02d',key,round(100*ak));
                if ~isfield(full_tracking.(arrangement).(spacing),wave), continue; end
                data = full_tracking.(arrangement).(spacing).(wave);
                if ~isstruct(data) || isempty(data), continue; end
                n_ok = 0;
                for p = 1:height(pairs)
                    t1 = pairs.Turbine1(p); t2 = pairs.Turbine2(p);
                    [time_ok,time_checked,time_reason,mismatch] = ...
                        intra_time_check(data,t1,t2,sampling_frequency,time_options);
                    for d = 1:numel(DOFs)
                        dof = DOFs{d}; x = []; y = [];
                        if t1<=numel(data) && isfield(data(t1),dof), x = data(t1).(dof); end
                        if t2<=numel(data) && isfield(data(t2),dof), y = data(t2).(dof); end
                        n_original = numel(x); valid_time = time_ok; reason_time = time_reason;
                        if time_ok && time_checked && ~isempty(x) && ~isempty(y) && ...
                                (numel(x)~=numel(data(t1).time) || numel(y)~=numel(data(t2).time))
                            valid_time = false; reason_time = "Signal/time-vector length mismatch";
                        end
                        if ~valid_time, x = []; y = []; end
                        out = intra_pair_metrics(x,y,sampling_frequency,fw,frequency_ratios, ...
                            welch_options,phase_options);
                        if ~valid_time, out.reason(:) = reason_time; out.n_total = n_original; end
                        result_id = result_id+1;
                        withinrow_details{result_id,1} = out; %#ok<SAGROW>
                        for j = 1:numel(frequency_ratios)
                            phase_shown = out.accepted(j) && out.MSC(j)>=phase_msc_min && ...
                                isfinite(out.cross_phase_rad(j));
                            records(end+1,:) = {result_id,string(arrangement),string(spacing), ...
                                string(wave),string(key),sx_D,lambda_D,ak,fw,pairs.RowNumber(p), ...
                                pairs.Pair(p),t1,t2,pairs.LocalPair(p),string(dof),frequency_ratios(j), ...
                                out.frequency_Hz(j),out.accepted(j),out.reason(j),out.MSC(j), ...
                                rad2deg(out.cross_phase_rad(j)),rad2deg(out.mean_phase_rad(j)), ...
                                out.cross_phase_rad(j)/(2*pi*out.frequency_Hz(j)),1/out.frequency_Hz(j), ...
                                out.R1(j),out.R2(j),rad2deg(out.axis_rad(j)),out.n_phase_windows(j), ...
                                out.phase_coverage(j),out.fraction_0(j),out.fraction_180(j), ...
                                out.fraction_other(j),out.adjacent_state_changes(j), ...
                                out.symmetric_fraction(j),out.antisymmetric_fraction(j),out.modal_balance(j), ...
                                out.phase_usable(j),phase_shown,out.pattern(j),out.Pxx(j),out.Pyy(j), ...
                                out.n_total,out.n_used,out.first_sample,out.last_sample,out.window_length, ...
                                out.n_windows,out.shortened_window,out.target_cycles(j), ...
                                time_checked,valid_time,reason_time,mismatch}; %#ok<SAGROW>
                        end
                        n_ok = n_ok+sum(out.accepted);
                    end
                end
                fprintf('%s %s %s: %d/%d frequency estimates accepted\n', ...
                    arrangement,spacing,wave,n_ok,height(pairs)*numel(DOFs)*numel(frequency_ratios))
            end
        end
    end
end
assert(~isempty(records),'No matching cases found.');
withinrow_results = cell2table(records,'VariableNames', ...
    {'ResultID','Arrangement','Spacing','Wave','WavelengthKey','Sx_D','Lambda_D','Steepness', ...
    'WaveFrequency_Hz','RowNumber','Pair','Turbine1','Turbine2','LocalPair','DOF','FrequencyRatio', ...
    'Frequency_Hz','Accepted','Reason','MSC','CrossPhase_deg','MeanPhase_deg','EquivalentDelay_s', ...
    'DelayAmbiguity_s','R1','R2','Axis_deg','NphaseWindows','PhaseCoverage','FractionNear0', ...
    'FractionNear180','FractionOther','AdjacentStateChanges','SymmetricEnergyFraction', ...
    'AntisymmetricEnergyFraction','ModalBalance','PhaseMetricsUsable','PhasePlotMask','Pattern', ...
    'Pxx','Pyy','Ntotal','Nused','FirstSample','LastSample','WindowLength','Nwindows', ...
    'ShortenedWindow','TargetCyclesPerWindow','TimebaseChecked','TimebaseAccepted', ...
    'TimebaseReason','MaxTimeMismatch_s'});
assert(any(withinrow_results.Accepted),'No usable estimates; inspect withinrow_results.Reason.');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DESCRIPTIVE COUNTS: DO NOT CONFUSE ACROSS-CASE COUNTS WITH WINDOW STATES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

summary_records = {};
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    for r = 1:numel(row_members.(arrangement))
        for d = 1:numel(DOFs)
            for j = 1:numel(frequency_ratios)
                Q = withinrow_results(withinrow_results.Arrangement==string(arrangement) & ...
                    withinrow_results.RowNumber==r & withinrow_results.DOF==string(DOFs{d}) & ...
                    withinrow_results.FrequencyRatio==frequency_ratios(j),:);
                shown = Q.PhasePlotMask;
                near0 = abs(Q.CrossPhase_deg)<=phase_options.angle_tolerance_deg;
                near180 = abs(Q.CrossPhase_deg)>=180-phase_options.angle_tolerance_deg;
                summary_records(end+1,:) = {string(arrangement),r,string(DOFs{d}),frequency_ratios(j), ...
                    height(Q),sum(Q.Accepted),sum(shown),sum(shown & near0),sum(shown & near180), ...
                    sum(shown & ~near0 & ~near180),sum(Q.PhaseMetricsUsable), ...
                    sum(Q.Pattern=="Opposing near-0/180 clusters")}; %#ok<SAGROW>
            end
        end
    end
end
withinrow_summary = cell2table(summary_records,'VariableNames', ...
    {'Arrangement','RowNumber','DOF','FrequencyRatio','Ncomputed','Naccepted','NphaseShown', ...
    'NmeanNear0','NmeanNear180','NmeanOther','NphaseMetricsUsable','NOpposingClusterCandidates'});
fprintf('\nYaw descriptive counts (mean-phase bins vs within-record candidates):\n')
disp(withinrow_summary(withinrow_summary.DOF=="yaw_kal",:))

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OVERVIEWS: LAYOUT ROWS, PHYSICAL-ROW COLUMNS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

withinrow_figures = struct;
paper_colors = struct('LM2',[1,190/255,11/255],'LM3',[251/255,86/255,7/255], ...
    'LM4',[1,0,110/255],'LM5',[131/255,56/255,236/255]);
colors = lines(numel(wavelengths));
for w = 1:numel(wavelengths)
    key = ['LM',num2str(wavelengths(w))];
    if isfield(paper_colors,key), colors(w,:) = paper_colors.(key); end
end
markers = {'o','s','^','d','v','>'};
available = withinrow_results(withinrow_results.Accepted,:);
if exclude_shortened_windows_from_plots, available = available(~available.ShortenedWindow,:); end
lambda_values = arrayfun(@(w)wavelengths_from_string.(['LM',num2str(w)]),wavelengths);
for d = 1:numel(selected_DOFs)
    dof = selected_DOFs{d}; dof_label = DOF_names{strcmp(DOFs,dof)};
    for j = 1:numel(plot_frequency_ratios)
        alpha = plot_frequency_ratios(j);
        for mode = 1:2
            if mode==1 && ~plot_phase_overview, continue; end
            if mode==2 && ~plot_concentration_overview, continue; end
            fig = figure('Color','white','Units','centimeters','Position',[5,5,20,10]);
            tiles = tiledlayout(numel(farm_arrangements),nrows,'Padding','compact','TileSpacing','compact');
            for a = 1:numel(farm_arrangements)
                arrangement = farm_arrangements{a};
                for r = 1:nrows
                    ax = nexttile(tiles); hold(ax,'on');
                    if mode==1
                        Q = available(available.Arrangement==string(arrangement) & ...
                            available.RowNumber==r & available.DOF==string(dof) & ...
                            available.FrequencyRatio==alpha & available.PhasePlotMask,:);
                        yline(ax,0,':k','HandleVisibility','off');
                        xlim(ax,[min(lambda_values)-0.25,max(lambda_values)+0.25]);
                        xticks(ax,sort(lambda_values)); ylim(ax,[-180,180]); yticks(ax,-180:90:180);
                    else
                        % NO MSC threshold here: opposing states may cancel MSC.
                        Q = available(available.Arrangement==string(arrangement) & ...
                            available.RowNumber==r & available.DOF==string(dof) & ...
                            available.FrequencyRatio==alpha & available.PhaseMetricsUsable,:);
                        xline(ax,phase_options.R1_high,':','Color',[.6,.6,.6],'HandleVisibility','off');
                        yline(ax,phase_options.R2_high,':','Color',[.6,.6,.6],'HandleVisibility','off');
                        xlim(ax,[0,1]); ylim(ax,[0,1]); xticks(ax,0:0.5:1); yticks(ax,0:0.5:1);
                    end
                    for w = 1:numel(wavelengths)
                        key = string(['LM',num2str(wavelengths(w))]);
                        for p = 1:numel(local_pair_keys)
                            for st = 1:numel(wave_steepnesses)
                                take = Q.WavelengthKey==key & Q.LocalPair==string(local_pair_keys{p}) & ...
                                    abs(Q.Steepness-wave_steepnesses(st))<1e-10;
                                if ~any(take), continue; end
                                if mode==1, xx = Q.Lambda_D(take); yy = Q.CrossPhase_deg(take);
                                else, xx = Q.R1(take); yy = Q.R2(take); end
                                face = 'none'; if filled_markers, face = 'flat'; end
                                scatter(ax,xx,yy,marker_size,colors(w,:), ...
                                    markers{1+mod(p-1,numel(markers))},'MarkerFaceColor',face, ...
                                    'MarkerEdgeAlpha',steepness_opacity(st), ...
                                    'MarkerFaceAlpha',steepness_opacity(st),'LineWidth',1,'HandleVisibility','off');
                            end
                        end
                    end
                    if r<=numel(row_members.(arrangement))
                        ids = row_members.(arrangement){r};
                        title(ax,sprintf('Row %d: [%s]',r,char(strjoin(string(ids),','))), ...
                            'FontSize',tickFontSize);
                    end
                    if isempty(Q)
                        text(ax,.5,.5,'No eligible cases','Units','normalized', ...
                            'HorizontalAlignment','center','FontSize',tickFontSize);
                    end
                    if r==1
                        if mode==1, ylabel(ax,{arrangement,'Phase lag (deg)'},'FontSize',labelFontSize);
                        else, ylabel(ax,{arrangement,'R_2'},'FontSize',labelFontSize); end
                    end
                    set(ax,'FontSize',tickFontSize,'Box','on');
                    if a==1 && r==1
                        legend_ax = ax;
                        [handles,labels] = intra_legend(ax,wavelengths,lambda_values,colors, ...
                            local_pair_labels,markers,wave_steepnesses,steepness_opacity,marker_size,filled_markers);
                    end
                end
            end
            leg = legend(legend_ax,handles,labels,'Interpreter','tex','Orientation','horizontal', ...
                'NumColumns',4,'Box','off','FontSize',tickFontSize); leg.Layout.Tile = 'north';
            if mode==1
                xlabel(tiles,'$\lambda/D$','Interpreter','latex','FontSize',labelFontSize);
                title(tiles,sprintf('%s: within-row phase, f/f_{wave} = %g',dof_label,alpha),'FontSize',labelFontSize);
                name = sprintf('Phase_%s_F%03d',dof,round(100*alpha));
            else
                xlabel(tiles,'R_1: directional phase concentration','FontSize',labelFontSize);
                title(tiles,sprintf('%s: window-phase concentration, f/f_{wave} = %g',dof_label,alpha), ...
                    'FontSize',labelFontSize);
                name = sprintf('Concentration_%s_F%03d',dof,round(100*alpha));
            end
            withinrow_figures.(name) = fig;
        end
    end
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SELECTED EXAMPLE: SPECTRA, MSC, WINDOW PHASE, AND PHASE DISTRIBUTION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

withinrow_example = table;
if plot_example
    pick = withinrow_results.Arrangement==string(example_arrangement) & ...
        withinrow_results.Spacing==string(example_spacing) & ...
        withinrow_results.Wave==string(example_wave) & withinrow_results.RowNumber==example_row & ...
        withinrow_results.Turbine1==example_turbines(1) & ...
        withinrow_results.Turbine2==example_turbines(2) & withinrow_results.DOF==string(example_DOF);
    withinrow_example = withinrow_results(pick,:);
    if isempty(withinrow_example) || ~any(withinrow_example.Accepted)
        fprintf('Selected example unavailable or rejected; inspect withinrow_example/options.\n')
    else
        E = withinrow_example(1,:); out = withinrow_details{E.ResultID};
        data = full_tracking.(example_arrangement).(example_spacing).(example_wave);
        x = double(data(example_turbines(1)).(example_DOF)(:));
        y = double(data(example_turbines(2)).(example_DOF)(:));
        x = x(out.first_sample:out.last_sample); y = y(out.first_sample:out.last_sample);
        if ~strcmp(welch_options.detrend,'none')
            x = detrend(x,welch_options.detrend); y = detrend(y,welch_options.detrend);
        end
        win = hamming(out.window_length); overlap = round(welch_options.overlap*out.window_length);
        [px,f] = pwelch(x,win,overlap,[],sampling_frequency);
        [py,~] = pwelch(y,win,overlap,[],sampling_frequency);
        [msc,~] = mscohere(x,y,win,overlap,[],sampling_frequency);
        fig = figure('Color','white','Units','centimeters','Position',[5,5,18,12]);
        tiles = tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
        ax = nexttile(tiles); hold(ax,'on');
        semilogy(ax,f/E.WaveFrequency_Hz,px,'LineWidth',1.2, ...
            'DisplayName',sprintf('Turbine %d',example_turbines(1)));
        semilogy(ax,f/E.WaveFrequency_Hz,py,'LineWidth',1.2, ...
            'DisplayName',sprintf('Turbine %d',example_turbines(2)));
        set(ax,'YScale','log'); xline(ax,frequency_ratios,':k','HandleVisibility','off');
        xlim(ax,[0,2.2]); ylabel(ax,'PSD'); xlabel(ax,'f/f_{wave}');
        title(ax,'Individual motion spectra'); legend(ax,'Box','off','FontSize',tickFontSize);
        ax = nexttile(tiles); hold(ax,'on');
        plot(ax,f/E.WaveFrequency_Hz,msc,'k','LineWidth',1.2);
        plot(ax,frequency_ratios,out.MSC,'o','MarkerFaceColor','white','MarkerEdgeColor','k');
        xline(ax,frequency_ratios,':k'); yline(ax,phase_msc_min,':','Color',[.6,.6,.6]);
        xlim(ax,[0,2.2]); ylim(ax,[0,1]); ylabel(ax,'MSC'); xlabel(ax,'f/f_{wave}');
        title(ax,'Within-row coherence');
        phase_colors = lines(numel(frequency_ratios));
        ax = nexttile(tiles); hold(ax,'on');
        for j = 1:numel(frequency_ratios)
            valid = out.window_phase_valid(:,j); t = out.window_center_time_s*E.WaveFrequency_Hz;
            phase = rad2deg(out.window_phase_rad(:,j));
            scatter(ax,t(valid),phase(valid),24,phase_colors(j,:),'filled', ...
                'DisplayName',sprintf('f/f_{wave} = %g',frequency_ratios(j)));
            scatter(ax,t(~valid),phase(~valid),16,[.65,.65,.65],'x','HandleVisibility','off');
        end
        yline(ax,0,':k','HandleVisibility','off'); ylim(ax,[-180,180]); yticks(ax,-180:90:180);
        xlabel(ax,'t/T_{wave}'); ylabel(ax,'Window phase difference (deg)');
        title(ax,'Phase evolution across Welch windows');
        legend(ax,'Box','off','FontSize',tickFontSize);
        ax = nexttile(tiles); hold(ax,'on');
        for j = 1:numel(frequency_ratios)
            valid = out.window_phase_valid(:,j);
            if ~any(valid), continue; end
            histogram(ax,rad2deg(out.window_phase_rad(valid,j)),-180:20:180, ...
                'Normalization','probability','DisplayStyle','stairs','LineWidth',1.3, ...
                'EdgeColor',phase_colors(j,:),'DisplayName',sprintf('f/f_{wave} = %g',frequency_ratios(j)));
        end
        xline(ax,0,':k','HandleVisibility','off'); xlim(ax,[-180,180]); xticks(ax,-180:90:180);
        xlabel(ax,'Window phase difference (deg)'); ylabel(ax,'Fraction of valid windows');
        title(ax,'Window-phase distribution'); legend(ax,'Box','off','FontSize',tickFontSize);
        title(tiles,sprintf('%s %s %s, row %d, T%d-T%d, %s',example_arrangement, ...
            example_spacing,example_wave,example_row,example_turbines(1),example_turbines(2),example_DOF), ...
            'Interpreter','none','FontSize',labelFontSize);
        axs = findall(fig,'Type','axes'); set(axs,'FontSize',tickFontSize,'Box','on');
        withinrow_figures.SelectedExample = fig;
        disp(withinrow_example(:,{'FrequencyRatio','MSC','CrossPhase_deg','R1','R2','Axis_deg', ...
            'FractionNear0','FractionNear180','NphaseWindows','Pattern'}))
    end
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONAL SAVING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if save_results || export_figures
    if ~isfolder(output_folder), mkdir(output_folder); end
end
if save_results
    save(fullfile(output_folder,'OffshoreTurbines_IntraRow_Synchronization.mat'), ...
        'withinrow_results','withinrow_details','withinrow_summary','withinrow_pair_catalog', ...
        'withinrow_example','row_members','DOFs','DOF_names','frequency_ratios', ...
        'sampling_frequency','welch_options','phase_options','time_options','phase_msc_min', ...
        'farm_arrangements','farm_spacings','wavelengths','wave_steepnesses', ...
        'forcing_frequencies','wavelengths_from_string','harmonic_cutoff','-v7.3');
    writetable(withinrow_results,fullfile(output_folder,'OffshoreTurbines_IntraRow_Synchronization.csv'));
    writetable(withinrow_summary,fullfile(output_folder,'OffshoreTurbines_IntraRow_Summary.csv'));
end
if export_figures
    names = fieldnames(withinrow_figures);
    for k = 1:numel(names)
        exportgraphics(withinrow_figures.(names{k}),fullfile(output_folder, ...
            ['OffshoreTurbines_IntraRow_',names{k},'.pdf']),'ContentType','vector');
    end
end
fprintf('\nComplete. Start with the yaw phase and concentration overviews.\n')
fprintf('withinrow_details{withinrow_results.ResultID(k)} retains window phases for table row k.\n')
fprintf('Pattern labels are exploratory; no inter-row lag or yaw sign has been corrected.\n')

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function out = intra_pair_metrics(x,y,fs,fw,ratios,opt,phaseopt)
    nf = numel(ratios); z = nan(1,nf);
    out = struct('frequency_ratio',ratios,'frequency_Hz',ratios*fw,'accepted',false(1,nf), ...
        'reason',strings(1,nf),'MSC',z,'cross_phase_rad',z,'mean_phase_rad',z,'R1',z,'R2',z, ...
        'axis_rad',z,'n_phase_windows',zeros(1,nf),'phase_coverage',z,'fraction_0',z, ...
        'fraction_180',z,'fraction_other',z,'adjacent_state_changes',z,'symmetric_fraction',z, ...
        'antisymmetric_fraction',z,'modal_balance',z,'phase_usable',false(1,nf), ...
        'pattern',repmat("Insufficient phase windows",1,nf),'Pxx',z,'Pyy',z, ...
        'Pxy',complex(z),'X',[],'Y',[],'window_phase_rad',[],'window_phase_valid',[], ...
        'window_center_time_s',[],'n_total',numel(x),'n_used',0,'first_sample',nan, ...
        'last_sample',nan,'window_length',nan,'n_windows',0,'shortened_window',false,'target_cycles',z);
    if ~isnumeric(x) || ~isnumeric(y) || ~isreal(x) || ~isreal(y) || ...
            isempty(x) || isempty(y) || ~isvector(x) || ~isvector(y)
        out.reason(:) = "Missing or malformed signal"; return
    end
    if numel(x)~=numel(y), out.reason(:) = "Unequal signal lengths"; return; end
    x = double(x(:)); y = double(y(:));
    edges = diff([false;isfinite(x) & isfinite(y);false]);
    starts = find(edges==1); stops = find(edges==-1)-1;
    if isempty(starts), out.reason(:) = "No jointly finite samples"; return; end
    [~,best] = max(stops-starts+1); out.first_sample = starts(best); out.last_sample = stops(best);
    x = x(starts(best):stops(best)); y = y(starts(best):stops(best));
    N = numel(x); out.n_used = N; L = round(opt.n_periods*fs/fw);
    if L>N, L = floor(N/4); out.shortened_window = true; end
    out.window_length = L; out.target_cycles = out.frequency_Hz*L/fs;
    if L<4, out.reason(:) = "Too few common samples"; return; end
    overlap = round(opt.overlap*L); hop = L-overlap; K = 1+floor((N-L)/hop); out.n_windows = K;
    if K<opt.min_windows, out.reason(:) = "Too few Welch windows"; return; end
    nx = norm(x); ny = norm(y);
    if ~strcmp(opt.detrend,'none')
        assert(ismember(opt.detrend,{'linear','constant'}),'Unknown detrending option.');
        x = detrend(x,opt.detrend); y = detrend(y,opt.detrend);
    end
    if norm(x)<=100*eps*max(nx,realmin) || norm(y)<=100*eps*max(ny,realmin)
        out.reason(:) = "Zero or negligible detrended signal"; return
    end
    win = hamming(L); kernel = win.*exp(-1i*2*pi*((0:L-1)'/fs)*out.frequency_Hz);
    X = complex(zeros(K,nf)); Y = X;
    for k = 1:K
        ix = (k-1)*hop+(1:L); X(k,:) = sum(x(ix).*kernel,1); Y(k,:) = sum(y(ix).*kernel,1);
    end
    out.X = X; out.Y = Y;
    out.window_center_time_s = ((out.first_sample-1)+(0:K-1)'*hop+(L-1)/2)/fs;
    cross = X.*conj(Y); scale = 2/(fs*sum(win.^2));
    out.Pxx = scale*mean(abs(X).^2,1); out.Pyy = scale*mean(abs(Y).^2,1);
    out.Pxy = scale*mean(cross,1); den = sqrt(out.Pxx.*out.Pyy);
    good = isfinite(den) & den>0 & isfinite(out.Pxy); out.accepted = good;
    C = complex(nan(1,nf)); C(good) = out.Pxy(good)./den(good);
    out.MSC(good) = min(1,max(0,abs(C(good)).^2));
    pg = good & abs(C)>0; out.cross_phase_rad(pg) = angle(C(pg));
    out.reason(:) = "Undefined target-frequency spectrum"; out.reason(good) = "Accepted";
    phase = angle(cross); phase(abs(cross)==0 | ~isfinite(cross)) = nan;
    cutoff_x = phaseopt.amplitude_fraction*sqrt(mean(abs(X).^2,1));
    cutoff_y = phaseopt.amplitude_fraction*sqrt(mean(abs(Y).^2,1));
    valid = isfinite(phase) & abs(X)>cutoff_x & abs(Y)>cutoff_y;
    out.window_phase_rad = phase; out.window_phase_valid = valid;
    for j = 1:nf
        if ~good(j), continue; end
        eplus = mean(abs((X(:,j)+Y(:,j))/sqrt(2)).^2);
        eminus = mean(abs((X(:,j)-Y(:,j))/sqrt(2)).^2);
        out.symmetric_fraction(j) = eplus/(eplus+eminus);
        out.antisymmetric_fraction(j) = eminus/(eplus+eminus);
        out.modal_balance(j) = (eplus-eminus)/(eplus+eminus);
        v = valid(:,j); n = sum(v); out.n_phase_windows(j) = n; out.phase_coverage(j) = n/K;
        if n==0, continue; end
        phi = phase(v,j); c1 = mean(exp(1i*phi)); c2 = mean(exp(2i*phi));
        out.R1(j) = min(1,abs(c1)); out.R2(j) = min(1,abs(c2));
        if abs(c1)>1e-12, out.mean_phase_rad(j) = angle(c1); end
        if abs(c2)>1e-12, out.axis_rad(j) = angle(c2)/2; end
        near0 = abs(rad2deg(phi))<=phaseopt.angle_tolerance_deg;
        near180 = abs(rad2deg(phi))>=180-phaseopt.angle_tolerance_deg;
        out.fraction_0(j) = mean(near0); out.fraction_180(j) = mean(near180);
        out.fraction_other(j) = mean(~near0 & ~near180);
        state = nan(K,1); state(v) = -1; iv = find(v);
        state(iv(near0)) = 0; state(iv(near180)) = 1;
        out.adjacent_state_changes(j) = sum(isfinite(state(1:end-1)) & ...
            isfinite(state(2:end)) & state(1:end-1)>=0 & state(2:end)>=0 & ...
            abs(diff(state))==1);
        out.phase_usable(j) = n>=phaseopt.min_windows && out.target_cycles(j)>=phaseopt.min_cycles_per_window;
        if out.phase_usable(j), out.pattern(j) = intra_pattern(out,j,phaseopt); end
    end
end

function label = intra_pattern(out,j,opt)
    if out.R1(j)>=opt.R1_high
        mean_deg = rad2deg(out.mean_phase_rad(j));
        if abs(mean_deg)<=opt.angle_tolerance_deg
            label = "Concentrated near 0";
        elseif abs(mean_deg)>=180-opt.angle_tolerance_deg
            label = "Concentrated near 180";
        else
            label = "Concentrated other phase";
        end
    elseif out.R2(j)>=opt.R2_high
        if abs(rad2deg(out.axis_rad(j)))<=opt.angle_tolerance_deg
            if min(out.fraction_0(j),out.fraction_180(j))>=opt.min_state_fraction
                label = "Opposing near-0/180 clusters";
            else
                label = "Axial near 0/180, uneven occupancy";
            end
        else
            label = "Axial organization at another angle";
        end
    else
        label = "Broad or varying phase";
    end
end

function [ok,checked,reason,mismatch] = intra_time_check(data,t1,t2,fs,opt)
    ok = false; checked = false; mismatch = nan; reason = "Missing turbine or time vector";
    if max(t1,t2)>numel(data), return; end
    if ~isfield(data,'time') || isempty(data(t1).time) || isempty(data(t2).time)
        if ~opt.require_time_vectors, ok = true; reason = "Time vectors absent; synchronization assumed"; end
        return
    end
    checked = true; a = data(t1).time; b = data(t2).time;
    if ~isnumeric(a) || ~isnumeric(b) || ~isreal(a) || ~isreal(b) || ...
            ~isvector(a) || ~isvector(b) || numel(a)~=numel(b) || numel(a)<2
        reason = "Malformed or unequal time vectors"; return
    end
    a = double(a(:)); b = double(b(:));
    if any(~isfinite(a)) || any(~isfinite(b)), reason = "Nonfinite time vector"; return; end
    mismatch = max(abs(a-b));
    if mismatch>opt.alignment_tolerance_samples/fs, reason = "Time vectors are not aligned"; return; end
    if any(abs(diff(a)-1/fs)>opt.sample_interval_relative_tolerance/fs) || ...
            any(abs(diff(b)-1/fs)>opt.sample_interval_relative_tolerance/fs)
        reason = "Sampling rate mismatch or irregular sampling"; return
    end
    ok = true; reason = "Aligned regular time vectors";
end

function [handles,labels] = intra_legend(ax,waves,lambda,colors,pair_labels,markers,ak,opacity,sz,filled)
    nh = numel(waves)+numel(pair_labels)+numel(ak);
    handles = gobjects(1,nh); labels = cell(1,nh); h = 0;
    for w = 1:numel(waves)
        h = h+1; handles(h) = plot(ax,nan,nan,'-','Color',colors(w,:),'LineWidth',1.5);
        labels{h} = sprintf('\\lambda/D = %g',lambda(w));
    end
    face = 'none'; if filled, face = 'flat'; end
    for p = 1:numel(pair_labels)
        h = h+1; handles(h) = scatter(ax,nan,nan,sz,[.2,.2,.2], ...
            markers{1+mod(p-1,numel(markers))},'MarkerFaceColor',face,'LineWidth',1);
        labels{h} = pair_labels{p};
    end
    for s = 1:numel(ak)
        h = h+1; handles(h) = scatter(ax,nan,nan,sz,[0,0,0],'o','MarkerFaceColor',face, ...
            'MarkerEdgeAlpha',opacity(s),'MarkerFaceAlpha',opacity(s),'LineWidth',1);
        labels{h} = sprintf('ak = %.2f',ak(s));
    end
end

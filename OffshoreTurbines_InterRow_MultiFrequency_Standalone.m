%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INTER-ROW MOTION: PHASE AND EQUIVALENT DELAY AT FOUR FREQUENCIES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run directly; reuses full_tracking, otherwise loads the tracking MAT file.
% Requires Signal Processing Toolbox (hamming).
%
% Computes ALL SIX DOFs at f/fw = 0.5, 1, 1.5, 2, independently per case.
% Every frequency uses the SAME valid interval, linear detrend, 24-primary-
% wave-period Hamming segments, and 50% overlap. Direct Fourier evaluation
% uses each EXACT target frequency; no nearest-bin or peak selection.
%
% Positive phase/delay = downstream motion lags upstream motion.
% Phase is wrapped to +/-180 deg. EquivalentDelay_s is a PRINCIPAL phase
% delay, ambiguous by integer multiples of 1/f; it is not a unique transit
% time. No prediction is used to select a measured phase/delay branch.
%
% Reference hypothesis: each component inherits the primary wave's transit
% time dx/cw, giving expected phase = wrap(2*pi*(f/fw)*dx/lambda).
% This is a hypothesis, not a dispersion law for free waves at other f.
%
% Outputs:
% multifrequency_results: long table, one row per case/row-pair/DOF/frequency.
% multifrequency_metrics.Inline.SX45.LM4_AK12.R1_R2.pitch_kal: 4-frequency result.
% harmonic_consistency: wrapped departures from a common-delay hypothesis.
% multifrequency_figures.Inline_F050: six-DOF phase plot at f/fw = 0.5.
% row_pair_catalog: explicit row/turbine mapping.
%
% By default plots 0.5 and 1 for each layout, with wavelength color, row-pair
% marker, steepness opacity, and NO error bars. No cases/layouts are averaged.
% Each component has its own MSC display screen, not a significance test.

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
row_turbines.Inline = [2,5,8,10];
row_turbines.Staggered = [2,4,7,9];
row_pairs = [1,2;2,3;3,4];

wavelengths_from_string = struct('LM2',2,'LM25',2.5, ...
    'LM3',3,'LM33',5/1.5,'LM4',4,'LM5',5);
forcing_frequencies = struct('LM2',2.2813,'LM25',2.0402, ...
    'LM3',1.8617,'LM33',1.7651,'LM4',1.6075,'LM5',1.4273);
DOFs = {'x_kal','y_kal','z_kal','roll_kal','pitch_kal','yaw_kal'};
DOF_names = {'Surge','Heave','Sway','Roll','Pitch','Yaw'};

frequency_ratios = [0.5,1,1.5,2]; % All four are always retained in outputs.
sampling_frequency = 30;
welch_options.n_periods = 24; % Primary-wave periods, NOT target periods.
welch_options.overlap = 0.5;
welch_options.detrend = 'linear';
welch_options.min_windows = 2;
time_options.require_time_vectors = true;
time_options.alignment_tolerance_samples = 0.01;
time_options.sample_interval_relative_tolerance = 0.01;

wave_direction_sign = 1; % +1 downstream, -1 upstream, collinear waves.
phase_msc_min = 0;     % Applied INDEPENDENTLY at each target frequency.
exclude_shortened_windows_from_plots = false;

make_plots = true;
plot_frequency_ratios = [0.5,1]; % Change to [0.5,1,1.5,2] to inspect all.
selected_DOFs = DOFs;
combine_layouts = false; % true overlays raw cases from both arrangements.
plot_quantity = 'phase'; % 'phase' or 'delay_Twave' (dimensionless delay).
filled_markers = true;   % false restores open markers.
marker_size = 30;        % Scatter area, points squared.
steepness_opacity = linspace(0.4,1,numel(wave_steepnesses));
tickFontSize = 8;
labelFontSize = 10;

save_results = false;
export_figures = false;
output_folder = fullfile(offshore_path,'Publishing/PowerMotion/Tracking/Results');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% VALIDATE AND LOAD
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

assert(exist('hamming','file')~=0,'Requires Signal Processing Toolbox.');
assert(isequal(frequency_ratios,[0.5,1,1.5,2]), ...
    'Keep the four analysis frequencies; use plot_frequency_ratios to select figures.');
assert(all(ismember(plot_frequency_ratios,frequency_ratios)));
assert(~isempty(selected_DOFs) && all(ismember(selected_DOFs,DOFs)));
assert(ismember(plot_quantity,{'phase','delay_Twave'}));
assert(ismember(wave_direction_sign,[-1,1]));
assert(phase_msc_min>=0 && phase_msc_min<=1);
assert(sampling_frequency>0 && welch_options.n_periods>0);
assert(welch_options.overlap>=0 && welch_options.overlap<1);
assert(welch_options.min_windows>=2);
assert(size(row_pairs,2)==2 && ~isempty(row_pairs) && ...
    all(row_pairs(:,2)>row_pairs(:,1)) && all(row_pairs(:)>=1) && ...
    all(row_pairs(:)==fix(row_pairs(:))));
assert(numel(steepness_opacity)==numel(wave_steepnesses) && ...
    all(steepness_opacity>=0 & steepness_opacity<=1));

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

catalog_records = {};
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a}; ids = row_turbines.(arrangement);
    assert(max(row_pairs(:))<=numel(ids) && numel(unique(ids))==numel(ids) && ...
        all(ids>0 & ids==fix(ids)),'Check row_turbines and row_pairs.');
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
for w = 1:numel(wavelengths)
    key = ['LM',num2str(wavelengths(w))];
    assert(isfield(forcing_frequencies,key) && isfield(wavelengths_from_string,key), ...
        'Unknown wavelength key: %s',key);
    assert(forcing_frequencies.(key)>0 && ...
        max(frequency_ratios)*forcing_frequencies.(key)<sampling_frequency/2, ...
        'A target frequency reaches/exceeds Nyquist: %s',key);
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COMPUTE FOUR TARGETS FOR EACH CASE / ROW PAIR / DOF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

multifrequency_metrics = struct;
records = {}; checks = {};
fprintf('\nComputing phase and principal delay at all four frequencies...\n')
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking,arrangement), continue; end
    ids = row_turbines.(arrangement);
    for s = 1:numel(farm_spacings)
        sx_D = farm_spacings(s); spacing = sprintf('SX%d',round(10*sx_D));
        if ~isfield(full_tracking.(arrangement),spacing), continue; end
        for w = 1:numel(wavelengths)
            key = ['LM',num2str(wavelengths(w))];
            lambda_D = wavelengths_from_string.(key); fw = forcing_frequencies.(key);
            for st = 1:numel(wave_steepnesses)
                ak = wave_steepnesses(st);
                wave = sprintf('%s_AK%02d',key,round(100*ak));
                if ~isfield(full_tracking.(arrangement).(spacing),wave), continue; end
                data = full_tracking.(arrangement).(spacing).(wave);
                if ~isstruct(data) || isempty(data), continue; end
                case_accepted = 0;
                for p = 1:size(row_pairs,1)
                    r1 = row_pairs(p,1); r2 = row_pairs(p,2);
                    t1 = ids(r1); t2 = ids(r2); pair = sprintf('R%d_R%d',r1,r2);
                    dx_D = (r2-r1)*sx_D; dx_lambda = dx_D/lambda_D;
                    [time_ok,time_checked,time_reason,time_mismatch] = ...
                        check_multifrequency_time(data,t1,t2,sampling_frequency,time_options);
                    for d = 1:numel(DOFs)
                        dof = DOFs{d}; x = []; y = [];
                        if t1<=numel(data) && isfield(data(t1),dof), x = data(t1).(dof); end
                        if t2<=numel(data) && isfield(data(t2),dof), y = data(t2).(dof); end
                        dof_time_ok = time_ok; dof_time_reason = time_reason;
                        if time_ok && time_checked && ~isempty(x) && ~isempty(y) && ...
                                (numel(x)~=numel(data(t1).time) || numel(y)~=numel(data(t2).time))
                            dof_time_ok = false;
                            dof_time_reason = "Signal length does not match its time vector";
                        end
                        if ~dof_time_ok
                            original_length = numel(x); x = []; y = [];
                        end
                        out = compute_target_lags(x,y,sampling_frequency,fw, ...
                            frequency_ratios,welch_options);
                        if ~dof_time_ok
                            out.reason(:) = dof_time_reason; out.n_total = original_length;
                        end
                        expected = wave_direction_sign*2*pi*frequency_ratios*dx_lambda;
                        out.expected_phase_rad = wrap_multifrequency_phase(expected);
                        out.phase_residual_rad = wrap_multifrequency_phase(out.phase_rad-expected);
                        out.equivalent_delay_s = out.phase_rad./(2*pi*out.frequency_Hz);
                        out.equivalent_delay_Twave = fw*out.equivalent_delay_s;
                        out.delay_ambiguity_s = 1./out.frequency_Hz;
                        out.expected_wave_delay_s = wave_direction_sign*dx_lambda/fw;
                        out.plot_mask = out.accepted & out.MSC>=phase_msc_min & isfinite(out.phase_rad);
                        out.timebase_checked = time_checked;
                        out.timebase_accepted = dof_time_ok;
                        out.timebase_reason = dof_time_reason;
                        out.max_time_mismatch_s = time_mismatch;
                        multifrequency_metrics.(arrangement).(spacing).(wave).(pair).(dof) = out;
                        for j = 1:numel(frequency_ratios)
                            records(end+1,:) = {string(arrangement),string(spacing),string(wave), ...
                                string(key),sx_D,lambda_D,ak,fw,string(pair),r1,r2,t1,t2, ...
                                string(dof),dx_D,dx_lambda,frequency_ratios(j),out.frequency_Hz(j), ...
                                out.accepted(j),out.reason(j),out.MSC(j),rad2deg(out.phase_rad(j)), ...
                                out.equivalent_delay_s(j),out.equivalent_delay_Twave(j), ...
                                out.delay_ambiguity_s(j),rad2deg(out.expected_phase_rad(j)), ...
                                rad2deg(out.phase_residual_rad(j)),out.expected_wave_delay_s, ...
                                out.Pxx(j),out.Pyy(j),out.Pxy(j),out.plot_mask(j),out.n_total, ...
                                out.n_used,out.first_sample,out.last_sample,out.window_length, ...
                                out.n_windows,out.shortened_window,out.target_cycles_per_window(j), ...
                                time_checked,dof_time_ok,dof_time_reason,time_mismatch}; %#ok<SAGROW>
                        end
                        % Frequency order is [0.5,1,1.5,2]. These are phase
                        % consistency diagnostics, NOT combined-delay estimates.
                        int_mismatch = wrap_multifrequency_phase(out.phase_rad(4)-2*out.phase_rad(2));
                        half_mismatch = wrap_multifrequency_phase(out.phase_rad(3)-3*out.phase_rad(1));
                        checks(end+1,:) = {string(arrangement),string(spacing),string(wave), ...
                            sx_D,lambda_D,ak,string(pair),string(dof),rad2deg(int_mismatch), ...
                            rad2deg(half_mismatch),all(out.plot_mask([2,4])), ...
                            all(out.plot_mask([1,3])),out.MSC(1),out.MSC(2),out.MSC(3),out.MSC(4)}; %#ok<SAGROW>
                        case_accepted = case_accepted+sum(out.accepted);
                    end
                end
                fprintf('%s %s %s: %d/%d frequency estimates accepted\n', ...
                    arrangement,spacing,wave,case_accepted, ...
                    size(row_pairs,1)*numel(DOFs)*numel(frequency_ratios))
            end
        end
    end
end
assert(~isempty(records),'No matching cases found; check the data/options.');
multifrequency_results = cell2table(records,'VariableNames', ...
    {'Arrangement','Spacing','Wave','WavelengthKey','Sx_D','Lambda_D','Steepness', ...
    'WaveFrequency_Hz','Pair','UpstreamRow','DownstreamRow','UpstreamTurbine', ...
    'DownstreamTurbine','DOF','DeltaX_D','DeltaX_Lambda','FrequencyRatio','Frequency_Hz', ...
    'Accepted','Reason','MSC','PhaseLag_deg','EquivalentDelay_s','EquivalentDelay_Twave', ...
    'DelayAmbiguity_s','ExpectedPhase_deg','PhaseResidual_deg','ExpectedWaveDelay_s', ...
    'Pxx','Pyy','Pxy','PlotMask','Ntotal','Nused','FirstSample','LastSample', ...
    'WindowLength','Nwindows','ShortenedWindow','TargetCyclesPerWindow', ...
    'TimebaseChecked','TimebaseAccepted','TimebaseReason','MaxTimeMismatch_s'});
harmonic_consistency = cell2table(checks,'VariableNames', ...
    {'Arrangement','Spacing','Wave','Sx_D','Lambda_D','Steepness','Pair','DOF', ...
    'IntegerMismatch_deg','HalfIntegerMismatch_deg','IntegerCheckMask', ...
    'HalfIntegerCheckMask','MSC_050','MSC_100','MSC_150','MSC_200'});
assert(any(multifrequency_results.Accepted), ...
    'No usable estimates. Inspect multifrequency_results.Reason.');
fprintf('\nFrequency-specific counts (MSC >= %.2f is a display screen):\n',phase_msc_min)
for j = 1:numel(frequency_ratios)
    take = multifrequency_results.FrequencyRatio==frequency_ratios(j);
    fprintf('f/fw = %3.1f: %d accepted, %d pass screen\n',frequency_ratios(j), ...
        sum(multifrequency_results.Accepted(take)),sum(multifrequency_results.PlotMask(take)))
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTS: SAME COLOR / MARKER / OPACITY AS THE SIX-DOF PHASE FIGURE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

multifrequency_figures = struct;
paper_colors = struct('LM2',[1,190/255,11/255], ...
    'LM3',[251/255,86/255,7/255],'LM4',[1,0,110/255], ...
    'LM5',[131/255,56/255,236/255]);
colors = lines(numel(wavelengths));
for w = 1:numel(wavelengths)
    key = ['LM',num2str(wavelengths(w))];
    if isfield(paper_colors,key), colors(w,:) = paper_colors.(key); end
end
markers = {'o','s','^','d','v','>'};
available = multifrequency_results(multifrequency_results.Accepted,:);
if exclude_shortened_windows_from_plots
    available = available(~available.ShortenedWindow,:);
end
plot_groups = farm_arrangements;
if combine_layouts, plot_groups = {'Combined'}; end
if make_plots && ~isempty(available)
    xlimits = [max(0,min(available.DeltaX_Lambda)-0.06),max(available.DeltaX_Lambda)+0.06];
    xx = linspace(xlimits(1),xlimits(2),2400);
    for j = 1:numel(plot_frequency_ratios)
        alpha = plot_frequency_ratios(j);
        % Multiply by alpha BEFORE wrapping, including for half frequencies.
        reference = rad2deg(wrap_multifrequency_phase(wave_direction_sign*2*pi*alpha*xx));
        jumps = [false,abs(diff(reference))>180]; reference(jumps) = nan;
        if strcmp(plot_quantity,'delay_Twave'), reference = reference/(360*alpha); end
        for g = 1:numel(plot_groups)
            group = plot_groups{g};
            T = available(available.FrequencyRatio==alpha & available.PlotMask,:);
            if ~combine_layouts, T = T(T.Arrangement==string(group),:); end
            fig = figure('Color','white','Units','centimeters','Position',[5,5,16,12]);
            tiles = tiledlayout(ceil(numel(selected_DOFs)/3),3, ...
                'Padding','compact','TileSpacing','compact');
            for d = 1:numel(selected_DOFs)
                ax = nexttile(tiles); hold(ax,'on');
                plot(ax,xx,reference,'k--','LineWidth',1,'HandleVisibility','off');
                yline(ax,0,':','Color',[.75,.75,.75],'HandleVisibility','off');
                Q = T(T.DOF==string(selected_DOFs{d}),:);
                for w = 1:numel(wavelengths)
                    key = string(['LM',num2str(wavelengths(w))]);
                    for p = 1:size(row_pairs,1)
                        for st = 1:numel(wave_steepnesses)
                            take = Q.WavelengthKey==key & Q.UpstreamRow==row_pairs(p,1) & ...
                                Q.DownstreamRow==row_pairs(p,2) & ...
                                abs(Q.Steepness-wave_steepnesses(st))<1e-10;
                            if ~any(take), continue; end
                            yy = Q.PhaseLag_deg(take);
                            if strcmp(plot_quantity,'delay_Twave'), yy = Q.EquivalentDelay_Twave(take); end
                            face = 'none'; if filled_markers, face = 'flat'; end
                            scatter(ax,Q.DeltaX_Lambda(take),yy,marker_size,colors(w,:), ...
                                markers{1+mod(p-1,numel(markers))},'MarkerFaceColor',face, ...
                                'MarkerEdgeAlpha',steepness_opacity(st), ...
                                'MarkerFaceAlpha',steepness_opacity(st), ...
                                'LineWidth',1,'HandleVisibility','off');
                        end
                    end
                end
                xlim(ax,xlimits);
                if strcmp(plot_quantity,'phase')
                    ylim(ax,[-180,180]); yticks(ax,-180:90:180);
                else
                    ylim(ax,[-1,1]/(2*alpha)); yticks(ax,(-2:2)/(4*alpha));
                end
                set(ax,'FontSize',tickFontSize,'Box','on');
                title(ax,DOF_names{strcmp(DOFs,selected_DOFs{d})},'FontSize',labelFontSize);
                if isempty(Q)
                    text(ax,.5,.5,'No cases pass MSC screen','Units','normalized', ...
                        'HorizontalAlignment','center','FontSize',tickFontSize);
                end
                if d==1
                    legend_ax = ax;
                    nh = numel(wavelengths)+size(row_pairs,1)+numel(wave_steepnesses);
                    handles = gobjects(1,nh); labels = cell(1,nh); h = 0;
                    for w = 1:numel(wavelengths)
                        h = h+1; key = ['LM',num2str(wavelengths(w))];
                        handles(h) = plot(ax,nan,nan,'-','Color',colors(w,:),'LineWidth',1.5);
                        labels{h} = sprintf('\\lambda/D = %g',wavelengths_from_string.(key));
                    end
                    face = 'none'; if filled_markers, face = 'flat'; end
                    for p = 1:size(row_pairs,1)
                        h = h+1;
                        handles(h) = scatter(ax,nan,nan,marker_size,[.2,.2,.2], ...
                            markers{1+mod(p-1,numel(markers))},'MarkerFaceColor',face,'LineWidth',1);
                        labels{h} = sprintf('Rows %d-%d',row_pairs(p,:));
                    end
                    for st = 1:numel(wave_steepnesses)
                        h = h+1;
                        handles(h) = scatter(ax,nan,nan,marker_size,[0,0,0],'o', ...
                            'MarkerFaceColor',face,'MarkerEdgeAlpha',steepness_opacity(st), ...
                            'MarkerFaceAlpha',steepness_opacity(st),'LineWidth',1);
                        labels{h} = sprintf('ak = %.2f',wave_steepnesses(st));
                    end
                end
            end
            leg = legend(legend_ax,handles,labels,'Interpreter','tex', ...
                'Orientation','horizontal','NumColumns',4,'Box','off','FontSize',tickFontSize);
            leg.Layout.Tile = 'north';
            xlabel(tiles,'$\Delta x/\lambda$','Interpreter','latex','FontSize',labelFontSize);
            if strcmp(plot_quantity,'phase')
                ylabel(tiles,'Phase lag (deg)','FontSize',labelFontSize);
            else
                ylabel(tiles,'$\tau_{eq}/T_{wave}$','Interpreter','latex','FontSize',labelFontSize);
            end
            title(tiles,sprintf('%s: f/f_{wave} = %g',group,alpha),'FontSize',labelFontSize);
            figure_key = sprintf('%s_F%03d',group,round(100*alpha));
            multifrequency_figures.(figure_key) = fig;
        end
    end
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONAL SAVING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% if save_results || export_figures
%     if ~isfolder(output_folder), mkdir(output_folder); end
% end
% if save_results
%     save(fullfile(output_folder,'OffshoreTurbines_InterRow_MultiFrequency.mat'), ...
%         'multifrequency_results','multifrequency_metrics','harmonic_consistency', ...
%         'row_pair_catalog','row_turbines','row_pairs','DOFs','DOF_names', ...
%         'frequency_ratios','sampling_frequency','welch_options','time_options', ...
%         'forcing_frequencies','wavelengths_from_string','wave_direction_sign', ...
%         'phase_msc_min','farm_arrangements','farm_spacings','wavelengths', ...
%         'wave_steepnesses','harmonic_cutoff','-v7.3');
%     % The in-memory/MAT table retains complex Pxy; CSV contains real metrics.
%     csv_results = removevars(multifrequency_results,'Pxy');
%     writetable(csv_results,fullfile(output_folder,'OffshoreTurbines_InterRow_MultiFrequency.csv'));
%     writetable(harmonic_consistency,fullfile(output_folder,'OffshoreTurbines_InterRow_HarmonicConsistency.csv'));
% end
% if export_figures
%     names = fieldnames(multifrequency_figures);
%     for k = 1:numel(names)
%         exportgraphics(multifrequency_figures.(names{k}),fullfile(output_folder, ...
%             ['OffshoreTurbines_InterRow_',names{k},'_',plot_quantity,'.pdf']),'ContentType','vector');
%     end
% end
% fprintf('\nComplete. Tables: multifrequency_results and harmonic_consistency.\n')
% fprintf('EquivalentDelay_s is ambiguous by DelayAmbiguity_s = 1/f.\n')

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function out = compute_target_lags(x,y,fs,fw,ratios,opt)
    nf = numel(ratios);
    out = struct('frequency_ratio',ratios,'frequency_Hz',ratios*fw, ...
        'accepted',false(1,nf),'reason',strings(1,nf),'MSC',nan(1,nf), ...
        'phase_rad',nan(1,nf),'coherency',complex(nan(1,nf)), ...
        'Pxx',nan(1,nf),'Pyy',nan(1,nf),'Pxy',complex(nan(1,nf)), ...
        'n_total',numel(x),'n_used',0,'first_sample',nan,'last_sample',nan, ...
        'window_length',nan,'n_windows',0,'shortened_window',false, ...
        'target_cycles_per_window',nan(1,nf));
    if ~isnumeric(x) || ~isnumeric(y) || ~isreal(x) || ~isreal(y) || ...
            isempty(x) || isempty(y) || ~isvector(x) || ~isvector(y)
        out.reason(:) = "Missing or malformed signal"; return
    end
    if numel(x)~=numel(y)
        out.reason(:) = "Unequal signal lengths; verify synchronization"; return
    end
    x = double(x(:)); y = double(y(:));
    edges = diff([false;isfinite(x) & isfinite(y);false]);
    starts = find(edges==1); stops = find(edges==-1)-1;
    if isempty(starts), out.reason(:) = "No jointly finite samples"; return; end
    [~,best] = max(stops-starts+1);
    out.first_sample = starts(best); out.last_sample = stops(best);
    x = x(starts(best):stops(best)); y = y(starts(best):stops(best));
    N = numel(x); out.n_used = N;
    L = round(opt.n_periods*fs/fw);
    if L>N, L = floor(N/4); out.shortened_window = true; end
    out.window_length = L; out.target_cycles_per_window = out.frequency_Hz*L/fs;
    if L<4, out.reason(:) = "Too few common samples"; return; end
    overlap = round(opt.overlap*L); hop = L-overlap;
    K = 1+floor((N-L)/hop); out.n_windows = K;
    if K<opt.min_windows, out.reason(:) = "Too few Welch windows"; return; end
    nx = norm(x); ny = norm(y);
    switch opt.detrend
        case 'linear'
            x = detrend(x,'linear'); y = detrend(y,'linear');
        case 'constant'
            x = detrend(x,'constant'); y = detrend(y,'constant');
        case 'none'
        otherwise
            error('Unknown detrending option: %s',opt.detrend)
    end
    if norm(x)<=100*eps*max(nx,realmin) || norm(y)<=100*eps*max(ny,realmin)
        out.reason(:) = "Zero or negligible detrended signal"; return
    end
    win = hamming(L);
    kernel = win.*exp(-1i*2*pi*((0:L-1)'/fs)*out.frequency_Hz);
    X = complex(zeros(K,nf)); Y = X;
    for k = 1:K
        ix = (k-1)*hop+(1:L);
        X(k,:) = sum(x(ix).*kernel,1);
        Y(k,:) = sum(y(ix).*kernel,1);
    end
    % One-sided PSD scale for strictly positive, sub-Nyquist frequencies.
    % This cancels in coherency, but makes Pxx/Pyy useful for diagnostics.
    scale = 2/(fs*sum(win.^2));
    out.Pxx = scale*mean(abs(X).^2,1);
    out.Pyy = scale*mean(abs(Y).^2,1);
    out.Pxy = scale*mean(X.*conj(Y),1); % Positive downstream lag.
    den = sqrt(out.Pxx.*out.Pyy);
    good = isfinite(den) & den>0 & isfinite(out.Pxy);
    out.coherency(good) = out.Pxy(good)./den(good);
    out.MSC(good) = min(1,max(0,abs(out.coherency(good)).^2));
    phase_good = good & abs(out.coherency)>0;
    out.phase_rad(phase_good) = angle(out.coherency(phase_good));
    out.accepted = good;
    out.reason(:) = "Undefined target-frequency spectrum";
    out.reason(good) = "Accepted";
    out.reason(good & ~phase_good) = "Accepted; zero cross-spectrum, undefined phase";
end

function [ok,checked,reason,mismatch] = check_multifrequency_time(data,t1,t2,fs,opt)
    ok = false; checked = false; mismatch = nan;
    reason = "Missing turbine or time vector";
    if max(t1,t2)>numel(data), return; end
    if ~isfield(data,'time') || isempty(data(t1).time) || isempty(data(t2).time)
        if ~opt.require_time_vectors
            ok = true; reason = "Time vectors absent; synchronization assumed";
        end
        return
    end
    checked = true; a = data(t1).time; b = data(t2).time;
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
        reason = "Configured sampling rate mismatch or irregular sampling"; return
    end
    ok = true; reason = "Aligned regular time vectors";
end

function phi = wrap_multifrequency_phase(phi)
    phi = angle(exp(1i*phi));
end

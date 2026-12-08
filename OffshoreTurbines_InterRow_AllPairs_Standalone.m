%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INTER-ROW MOTION: EVERY TURBINE COMBINATION BETWEEN NEIGHBORING ROWS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Standalone; reuses full_tracking, otherwise loads your tracking MAT file.
% ALL SIX DOFs at f/fw = 1 ONLY. Each pair is computed independently.
%
% Inline: 9 combinations per adjacent row pair, 27 per experimental case.
% Staggered: 6 combinations per adjacent row pair, 18 per case.
% All lateral combinations are included, not just aligned/closest turbines.
% Plot every accepted pair passing its own MSC display threshold. No signal
% signs, measured phase branches, or time origins are adjusted. A consistent
% 180-degree offset can have high MSC and is retained like any other offset.
%
% Phase convention: positive = downstream turbine lags upstream turbine.
% Direct Fourier evaluation at the EXACT forcing frequency, using the same
% preprocessing as your preceding scripts: longest jointly finite interval,
% one linear detrend, 24-wave-period Hamming segments, 50% overlap.
%
% Prediction assumes collinear, spanwise-uniform waves: expected phase is
% wrap(2*pi*DeltaX/lambda), irrespective of lateral turbine separation.
% The optional +180-degree reference is an exploratory alternative, NOT a
% correction or a classification rule. Other physical offsets remain visible.
% No averaging over turbine pairs, spacing, steepness, or layouts; no jitter,
% error bars, sign alignment, or automatic phase folding modulo 180 degrees.
%
% Many pairs share turbines/records: points are not independent replicates.
% Layouts have different pair counts, so point density is not a farm mean.
% EquivalentDelay_s = phase/(2*pi*fw) is ambiguous by integer wave periods.
%
% Outputs:
% allpairs_results: one row per experimental case / turbine pair / DOF, incl. QC.
% allpairs_pair_catalog: all IDs and local positions used in the comparisons.
% allpairs_coverage: computed, accepted and displayed counts per layout/row-pair/DOF.
% allpairs_figures: figure handles.
%
% Default figures: two layout overviews (2-by-3), plus six side-by-side
% Inline/Staggered comparisons (one per DOF). Optional 2-by-4 paper layout.

close all; clc; clear

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONS AND PHYSICAL ROW MEMBERSHIP
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

offshore_path = "/Users/zeinsadek/Desktop/Experiments/Offshore";
harmonic_cutoff = 5;
farm_arrangements = {'Inline','Staggered'};
farm_spacings = [5,4.5,4,3.5,3];
wavelengths = [2,3,4,5]; % Add 25 and 33 for SX50-only cases.
wave_steepnesses = [0.06,0.09,0.12];

row_members.Inline = {[1,2,3],[4,5,6],[7,8,9],[10,11,12]};
row_members.Staggered = {[1,2,3],[4,5],[6,7,8],[9,10]};
row_pairs = [1,2;2,3;3,4];

wavelengths_from_string = struct('LM2',2,'LM25',2.5, ...
    'LM3',3,'LM33',5/1.5,'LM4',4,'LM5',5);
forcing_frequencies = struct('LM2',2.2813,'LM25',2.0402, ...
    'LM3',1.8617,'LM33',1.7651,'LM4',1.6075,'LM5',1.4273);
DOFs = {'x_kal','y_kal','z_kal','roll_kal','pitch_kal','yaw_kal'};
DOF_names = {'Surge','Heave','Sway','Roll','Pitch','Yaw'};
sampling_frequency = 30;
welch_options.n_periods = 24;
welch_options.overlap = 0.5;
welch_options.detrend = 'linear';
welch_options.min_windows = 2;
time_options.require_time_vectors = true;
time_options.alignment_tolerance_samples = 0.01;
time_options.sample_interval_relative_tolerance = 0.01;
wave_direction_sign = 1; % +1 downstream waves, -1 upstream waves.

phase_msc_min = 0.5; % Practical display criterion, not a significance test.
exclude_shortened_windows_from_plots = false;
plot_arrangement_overviews = true;
plot_DOF_comparisons = true;
plot_paper_layout = false;
paper_DOFs = {'y_kal','pitch_kal','x_kal','yaw_kal'}; % Heave, Pitch, Surge, Yaw.
show_antiphase_reference = true; % Dotted gray wave-prediction +180-degree line.
marker_size = 14;               % Smaller markers for the larger pair count.
filled_markers = true;
steepness_opacity = linspace(0.4,1,numel(wave_steepnesses));
show_point_counts = true;
tickFontSize = 8;
labelFontSize = 10;
save_results = false;
export_figures = false;
output_folder = fullfile(offshore_path,'Publishing/PowerMotion/Tracking/Results');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% VALIDATE, LOAD, AND ENUMERATE THE CARTESIAN PRODUCT OF EACH ROW PAIR
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

assert(exist('hamming','file')~=0,'Requires Signal Processing Toolbox.');
assert(sampling_frequency>0 && welch_options.n_periods>0);
assert(welch_options.overlap>=0 && welch_options.overlap<1 && welch_options.min_windows>=2);
assert(phase_msc_min>=0 && phase_msc_min<=1);
assert(ismember(wave_direction_sign,[-1,1]));
assert(size(row_pairs,2)==2 && ~isempty(row_pairs) && ...
    all(row_pairs(:,2)==row_pairs(:,1)+1) && all(row_pairs(:)>=1) && ...
    all(row_pairs(:)==fix(row_pairs(:))),'Specify adjacent physical row pairs.');
assert(numel(steepness_opacity)==numel(wave_steepnesses) && ...
    all(steepness_opacity>=0 & steepness_opacity<=1));
assert(all(ismember(paper_DOFs,DOFs)) && ~isempty(paper_DOFs));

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

catalog = {};
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a}; members = row_members.(arrangement);
    ids = [members{:}];
    assert(numel(unique(ids))==numel(ids) && all(ids>=1 & ids==fix(ids)), ...
        'Verify unique positive turbine IDs in the physical rows.');
    assert(max(row_pairs(:))<=numel(members),'A requested row does not exist.');
    for p = 1:size(row_pairs,1)
        r1 = row_pairs(p,1); r2 = row_pairs(p,2);
        upstream = members{r1}; downstream = members{r2};
        assert(~isempty(upstream) && ~isempty(downstream));
        for i = 1:numel(upstream)
            for j = 1:numel(downstream)
                catalog(end+1,:) = {string(arrangement),string(sprintf('R%d_R%d',r1,r2)), ...
                    r1,r2,upstream(i),downstream(j),i,j, ...
                    string(sprintf('T%d_T%d',upstream(i),downstream(j)))}; %#ok<SAGROW>
            end
        end
        fprintf('%s rows %d-%d: %d x %d = %d turbine pairs\n',arrangement,r1,r2, ...
            numel(upstream),numel(downstream),numel(upstream)*numel(downstream))
    end
end
allpairs_pair_catalog = cell2table(catalog,'VariableNames', ...
    {'Arrangement','RowPair','UpstreamRow','DownstreamRow','UpstreamTurbine', ...
    'DownstreamTurbine','UpstreamLocal','DownstreamLocal','TurbinePair'});
assert(height(unique(allpairs_pair_catalog(:,{'Arrangement','UpstreamTurbine','DownstreamTurbine'}))) ...
    ==height(allpairs_pair_catalog),'Duplicate turbine combinations in the row-pair catalog.');
for w = 1:numel(wavelengths)
    key = ['LM',num2str(wavelengths(w))];
    assert(isfield(forcing_frequencies,key) && isfield(wavelengths_from_string,key), ...
        'Unknown wavelength key: %s',key);
    assert(forcing_frequencies.(key)>0 && forcing_frequencies.(key)<sampling_frequency/2);
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INDEPENDENT PAIR / CASE / DOF CALCULATIONS AT f = fw
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

records = {};
fprintf('\nComputing every adjacent-row turbine combination...\n')
for a = 1:numel(farm_arrangements)
    arrangement = farm_arrangements{a};
    if ~isfield(full_tracking,arrangement), continue; end
    pairs = allpairs_pair_catalog(allpairs_pair_catalog.Arrangement==string(arrangement),:);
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
                n_accepted = 0; n_shown = 0;
                for p = 1:height(pairs)
                    t1 = pairs.UpstreamTurbine(p); t2 = pairs.DownstreamTurbine(p);
                    dx_D = (pairs.DownstreamRow(p)-pairs.UpstreamRow(p))*sx_D;
                    dx_lambda = dx_D/lambda_D;
                    expected = wave_direction_sign*2*pi*dx_lambda;
                    [time_ok,time_checked,time_reason,mismatch] = ...
                        allpairs_time_check(data,t1,t2,sampling_frequency,time_options);
                    for d = 1:numel(DOFs)
                        dof = DOFs{d}; x = []; y = [];
                        if t1<=numel(data) && isfield(data(t1),dof), x = data(t1).(dof); end
                        if t2<=numel(data) && isfield(data(t2),dof), y = data(t2).(dof); end
                        n_original = numel(x); valid_time = time_ok; reason_time = time_reason;
                        if time_ok && time_checked && ~isempty(x) && ~isempty(y) && ...
                                (numel(x)~=numel(data(t1).time) || numel(y)~=numel(data(t2).time))
                            valid_time = false; reason_time = "Signal length does not match time vector";
                        end
                        if ~valid_time, x = []; y = []; end
                        out = allpairs_fwave_metrics(x,y,sampling_frequency,fw,welch_options);
                        if ~valid_time, out.reason = reason_time; out.n_total = n_original; end
                        residual = angle(exp(1i*(out.phase_rad-expected)));
                        shown = out.accepted && out.MSC>=phase_msc_min && isfinite(out.phase_rad);
                        n_accepted = n_accepted+out.accepted; n_shown = n_shown+shown;
                        records(end+1,:) = {string(arrangement),string(spacing),string(wave), ...
                            string(key),sx_D,lambda_D,ak,fw,pairs.RowPair(p), ...
                            pairs.UpstreamRow(p),pairs.DownstreamRow(p),t1,t2, ...
                            pairs.UpstreamLocal(p),pairs.DownstreamLocal(p),pairs.TurbinePair(p), ...
                            string(dof),dx_D,dx_lambda,out.accepted,out.reason,out.MSC, ...
                            rad2deg(out.phase_rad),out.phase_rad/(2*pi*fw),1/fw, ...
                            rad2deg(angle(exp(1i*expected))),rad2deg(residual), ...
                            wave_direction_sign*dx_lambda/fw,out.Pxx,out.Pyy,out.Pxy,shown, ...
                            out.n_total,out.n_used,out.first_sample,out.last_sample,out.window_length, ...
                            out.n_windows,out.shortened_window,time_checked,valid_time,reason_time,mismatch}; %#ok<SAGROW>
                    end
                end
                fprintf('%s %s %s: %d/%d accepted, %d pass MSC screen\n', ...
                    arrangement,spacing,wave,n_accepted,height(pairs)*numel(DOFs),n_shown)
            end
        end
    end
end
assert(~isempty(records),'No matching experimental cases found.');
allpairs_results = cell2table(records,'VariableNames', ...
    {'Arrangement','Spacing','Wave','WavelengthKey','Sx_D','Lambda_D','Steepness', ...
    'WaveFrequency_Hz','RowPair','UpstreamRow','DownstreamRow','UpstreamTurbine', ...
    'DownstreamTurbine','UpstreamLocal','DownstreamLocal','TurbinePair','DOF', ...
    'DeltaX_D','DeltaX_Lambda','Accepted','Reason','MSC','PhaseLag_deg','EquivalentDelay_s', ...
    'DelayAmbiguity_s','ExpectedPhase_deg','PhaseResidual_deg','ExpectedWaveDelay_s', ...
    'Pxx','Pyy','Pxy','PlotMask','Ntotal','Nused','FirstSample','LastSample','WindowLength', ...
    'Nwindows','ShortenedWindow','TimebaseChecked','TimebaseAccepted','TimebaseReason','MaxTimeMismatch_s'});
assert(any(allpairs_results.Accepted),'No usable estimates; inspect allpairs_results.Reason.');

coverage = {};
for a = 1:numel(farm_arrangements)
    for p = 1:size(row_pairs,1)
        key = string(sprintf('R%d_R%d',row_pairs(p,:)));
        for d = 1:numel(DOFs)
            Q = allpairs_results(allpairs_results.Arrangement==string(farm_arrangements{a}) & ...
                allpairs_results.RowPair==key & allpairs_results.DOF==string(DOFs{d}),:);
            coverage(end+1,:) = {string(farm_arrangements{a}),key,string(DOFs{d}),height(Q), ...
                sum(Q.Accepted),sum(Q.PlotMask)}; %#ok<SAGROW>
        end
    end
end
allpairs_coverage = cell2table(coverage,'VariableNames', ...
    {'Arrangement','RowPair','DOF','Ncomputed','Naccepted','NpassMSC'});
fprintf('\nOverall: %d/%d accepted; %d pass MSC >= %.2f.\n', ...
    sum(allpairs_results.Accepted),height(allpairs_results),sum(allpairs_results.PlotMask),phase_msc_min)
disp(allpairs_coverage)

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: INDIVIDUAL POINTS, SAME ENCODING AS THE PREVIOUS PHASE FIGURES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

allpairs_figures = struct;
available = allpairs_results(allpairs_results.Accepted,:);
if exclude_shortened_windows_from_plots, available = available(~available.ShortenedWindow,:); end
assert(~isempty(available),'No accepted results remain after excluding shortened windows.');
paper_colors = struct('LM2',[1,190/255,11/255],'LM3',[251/255,86/255,7/255], ...
    'LM4',[1,0,110/255],'LM5',[131/255,56/255,236/255]);
colors = lines(numel(wavelengths));
lambda_values = zeros(size(wavelengths));
for w = 1:numel(wavelengths)
    key = ['LM',num2str(wavelengths(w))]; lambda_values(w) = wavelengths_from_string.(key);
    if isfield(paper_colors,key), colors(w,:) = paper_colors.(key); end
end
plot_options = struct('DOFs',{DOFs},'DOF_names',{DOF_names},'row_pairs',row_pairs, ...
    'wavelengths',wavelengths,'lambda_values',lambda_values,'colors',colors, ...
    'steepnesses',wave_steepnesses,'opacity',steepness_opacity,'marker_size',marker_size, ...
    'filled',filled_markers,'show_counts',show_point_counts,'phase_msc_min',phase_msc_min, ...
    'show_antiphase',show_antiphase_reference,'direction',wave_direction_sign, ...
    'tick_size',tickFontSize,'label_size',labelFontSize, ...
    'xlimits',[max(0,min(available.DeltaX_Lambda)-.06),max(available.DeltaX_Lambda)+.06]);

if plot_arrangement_overviews
    for a = 1:numel(farm_arrangements)
        arrangement = farm_arrangements{a};
        panels = [repmat({arrangement},numel(DOFs),1),DOFs(:)];
        allpairs_figures.([arrangement,'_Overview']) = allpairs_phase_panels(available, ...
            panels,2,3,[arrangement,': all turbine combinations, f/f_{wave} = 1'],'dof',plot_options);
    end
end
if plot_DOF_comparisons
    for d = 1:numel(DOFs)
        panels = [farm_arrangements(:),repmat(DOFs(d),numel(farm_arrangements),1)];
        allpairs_figures.(['Compare_',DOFs{d}]) = allpairs_phase_panels(available,panels, ...
            1,numel(farm_arrangements),[DOF_names{d},': all turbine combinations, f/f_{wave} = 1'], ...
            'layout',plot_options);
    end
end
if plot_paper_layout
    panels = cell(0,2);
    for a = 1:numel(farm_arrangements)
        panels = [panels;repmat(farm_arrangements(a),numel(paper_DOFs),1),paper_DOFs(:)];
    end
    allpairs_figures.PaperLayout = allpairs_phase_panels(available,panels, ...
        numel(farm_arrangements),numel(paper_DOFs), ...
        'All turbine combinations: f/f_{wave} = 1','paper',plot_options);
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OPTIONAL SAVING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% if save_results || export_figures
%     if ~isfolder(output_folder), mkdir(output_folder); end
% end
% if save_results
%     save(fullfile(output_folder,'OffshoreTurbines_InterRow_AllPairs.mat'), ...
%         'allpairs_results','allpairs_pair_catalog','allpairs_coverage','row_members','row_pairs', ...
%         'DOFs','DOF_names','sampling_frequency','welch_options','time_options','phase_msc_min', ...
%         'farm_arrangements','farm_spacings','wavelengths','wave_steepnesses', ...
%         'forcing_frequencies','wavelengths_from_string','wave_direction_sign','harmonic_cutoff', ...
%         'exclude_shortened_windows_from_plots','show_antiphase_reference','-v7.3');
%     csv_results = removevars(allpairs_results,'Pxy'); % MAT/table retain complex cross spectrum.
%     writetable(csv_results,fullfile(output_folder,'OffshoreTurbines_InterRow_AllPairs.csv'));
%     writetable(allpairs_pair_catalog,fullfile(output_folder,'OffshoreTurbines_InterRow_AllPairs_Catalog.csv'));
%     writetable(allpairs_coverage,fullfile(output_folder,'OffshoreTurbines_InterRow_AllPairs_Coverage.csv'));
% end
% if export_figures
%     names = fieldnames(allpairs_figures);
%     for k = 1:numel(names)
%         exportgraphics(allpairs_figures.(names{k}),fullfile(output_folder, ...
%             ['OffshoreTurbines_InterRow_AllPairs_',names{k},'.pdf']),'ContentType','vector');
%     end
% end
% fprintf('\nComplete. allpairs_results identifies every turbine pair and its raw phase.\n')
% fprintf('EquivalentDelay_s is a principal phase delay, ambiguous by 1/fw.\n')

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOCAL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function out = allpairs_fwave_metrics(x,y,fs,fw,opt)
    out = struct('accepted',false,'reason',"",'MSC',nan,'phase_rad',nan,'Pxx',nan, ...
        'Pyy',nan,'Pxy',complex(nan),'n_total',numel(x),'n_used',0,'first_sample',nan, ...
        'last_sample',nan,'window_length',nan,'n_windows',0,'shortened_window',false);
    if ~isnumeric(x) || ~isnumeric(y) || ~isreal(x) || ~isreal(y) || ...
            isempty(x) || isempty(y) || ~isvector(x) || ~isvector(y)
        out.reason = "Missing or malformed signal"; return
    end
    if numel(x)~=numel(y), out.reason = "Unequal signal lengths; verify synchronization"; return; end
    x = double(x(:)); y = double(y(:)); edges = diff([false;isfinite(x) & isfinite(y);false]);
    starts = find(edges==1); stops = find(edges==-1)-1;
    if isempty(starts), out.reason = "No jointly finite samples"; return; end
    [~,best] = max(stops-starts+1); out.first_sample = starts(best); out.last_sample = stops(best);
    x = x(starts(best):stops(best)); y = y(starts(best):stops(best));
    N = numel(x); out.n_used = N; L = round(opt.n_periods*fs/fw);
    if L>N, L = floor(N/4); out.shortened_window = true; end
    out.window_length = L;
    if L<4, out.reason = "Too few common samples"; return; end
    overlap = round(opt.overlap*L); hop = L-overlap; K = 1+floor((N-L)/hop); out.n_windows = K;
    if K<opt.min_windows, out.reason = "Too few Welch windows"; return; end
    nx = norm(x); ny = norm(y);
    if ~strcmp(opt.detrend,'none')
        assert(ismember(opt.detrend,{'linear','constant'}),'Unknown detrending option.');
        x = detrend(x,opt.detrend); y = detrend(y,opt.detrend);
    end
    if norm(x)<=100*eps*max(nx,realmin) || norm(y)<=100*eps*max(ny,realmin)
        out.reason = "Zero or negligible detrended signal"; return
    end
    win = hamming(L); kernel = win.*exp(-1i*2*pi*fw*(0:L-1)'/fs);
    X = complex(zeros(K,1)); Y = X;
    for k = 1:K
        ix = (k-1)*hop+(1:L); X(k) = sum(x(ix).*kernel); Y(k) = sum(y(ix).*kernel);
    end
    scale = 2/(fs*sum(win.^2));
    out.Pxx = scale*mean(abs(X).^2); out.Pyy = scale*mean(abs(Y).^2);
    out.Pxy = scale*mean(X.*conj(Y)); den = sqrt(out.Pxx*out.Pyy);
    if ~isfinite(den) || den<=0 || ~isfinite(out.Pxy)
        out.reason = "Undefined forcing-frequency spectrum"; return
    end
    C = out.Pxy/den; out.MSC = min(1,max(0,abs(C)^2));
    if abs(C)>0, out.phase_rad = angle(C); end
    out.accepted = true; out.reason = "Accepted";
end

function [ok,checked,reason,mismatch] = allpairs_time_check(data,t1,t2,fs,opt)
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
        reason = "Sampling-rate mismatch or irregular sampling"; return
    end
    ok = true; reason = "Aligned regular time vectors";
end

function fig = allpairs_phase_panels(T,panels,nrows,ncols,main_title,title_mode,opt)
    if strcmp(title_mode,'layout')
        width = 16; height_cm = 7;
    elseif strcmp(title_mode,'paper')
        width = 20; height_cm = 11;
    else
        width = 16; height_cm = 12;
    end
    fig = figure('Color','white','Units','centimeters','Position',[5,5,width,height_cm]);
    tiles = tiledlayout(nrows,ncols,'Padding','compact','TileSpacing','compact');
    xx = linspace(opt.xlimits(1),opt.xlimits(2),2400);
    primary = rad2deg(angle(exp(1i*opt.direction*2*pi*xx)));
    alternate = rad2deg(angle(exp(1i*(opt.direction*2*pi*xx+pi))));
    primary([false,abs(diff(primary))>180]) = nan;
    alternate([false,abs(diff(alternate))>180]) = nan;
    markers = {'o','s','^','d','v','>'};
    for k = 1:size(panels,1)
        arrangement = panels{k,1}; dof = panels{k,2};
        ax = nexttile(tiles); hold(ax,'on');
        allQ = T(T.Arrangement==string(arrangement) & T.DOF==string(dof),:);
        Q = allQ(allQ.MSC>=opt.phase_msc_min & isfinite(allQ.PhaseLag_deg),:);
        % Thin references behind raw pair estimates; neither selects a branch.
        plot(ax,xx,primary,'k--','LineWidth',1,'HandleVisibility','off');
        if opt.show_antiphase
            plot(ax,xx,alternate,':','Color',[.45,.45,.45],'LineWidth',1,'HandleVisibility','off');
        end
        yline(ax,0,':','Color',[.8,.8,.8],'HandleVisibility','off');
        for w = 1:numel(opt.wavelengths)
            key = string(['LM',num2str(opt.wavelengths(w))]);
            for p = 1:size(opt.row_pairs,1)
                pair = string(sprintf('R%d_R%d',opt.row_pairs(p,:)));
                for st = 1:numel(opt.steepnesses)
                    take = Q.WavelengthKey==key & Q.RowPair==pair & ...
                        abs(Q.Steepness-opt.steepnesses(st))<1e-10;
                    if ~any(take), continue; end
                    face = 'none'; if opt.filled, face = 'flat'; end
                    scatter(ax,Q.DeltaX_Lambda(take),Q.PhaseLag_deg(take),opt.marker_size,opt.colors(w,:), ...
                        markers{1+mod(p-1,numel(markers))},'MarkerFaceColor',face, ...
                        'MarkerEdgeAlpha',opt.opacity(st),'MarkerFaceAlpha',opt.opacity(st), ...
                        'LineWidth',.6,'HandleVisibility','off');
                end
            end
        end
        xlim(ax,opt.xlimits); ylim(ax,[-180,180]); yticks(ax,-180:90:180);
        set(ax,'FontSize',opt.tick_size,'Box','on');
        label = opt.DOF_names{strcmp(opt.DOFs,dof)};
        if strcmp(title_mode,'layout')
            title(ax,arrangement,'FontSize',opt.label_size);
        elseif strcmp(title_mode,'paper')
            if k<=ncols, title(ax,label,'FontSize',opt.label_size); end
            if mod(k-1,ncols)==0, ylabel(ax,arrangement,'FontSize',opt.label_size); end
        else
            title(ax,label,'FontSize',opt.label_size);
        end
        if isempty(Q)
            text(ax,.5,.5,'No cases pass MSC screen','Units','normalized', ...
                'HorizontalAlignment','center','FontSize',opt.tick_size);
        end
        if opt.show_counts
            text(ax,.02,.98,sprintf('%d shown / %d valid',height(Q),height(allQ)), ...
                'Units','normalized','VerticalAlignment','top','FontSize',max(6,opt.tick_size-1));
        end
        if k==1
            legend_ax = ax;
            nh = numel(opt.wavelengths)+size(opt.row_pairs,1)+numel(opt.steepnesses)+1+opt.show_antiphase;
            handles = gobjects(1,nh); labels = cell(1,nh); h = 0;
            for w = 1:numel(opt.wavelengths)
                h = h+1; handles(h) = plot(ax,nan,nan,'-','Color',opt.colors(w,:),'LineWidth',1.5);
                labels{h} = sprintf('\\lambda/D = %g',opt.lambda_values(w));
            end
            face = 'none'; if opt.filled, face = 'flat'; end
            for p = 1:size(opt.row_pairs,1)
                h = h+1; handles(h) = scatter(ax,nan,nan,opt.marker_size,[.2,.2,.2], ...
                    markers{1+mod(p-1,numel(markers))},'MarkerFaceColor',face);
                labels{h} = sprintf('Rows %d-%d',opt.row_pairs(p,:));
            end
            for st = 1:numel(opt.steepnesses)
                h = h+1; handles(h) = scatter(ax,nan,nan,opt.marker_size,[0,0,0],'o', ...
                    'MarkerFaceColor',face,'MarkerEdgeAlpha',opt.opacity(st),'MarkerFaceAlpha',opt.opacity(st));
                labels{h} = sprintf('ak = %.2f',opt.steepnesses(st));
            end
            h = h+1; handles(h) = plot(ax,nan,nan,'k--','LineWidth',1);
            labels{h} = 'Wave propagation';
            if opt.show_antiphase
                h = h+1; handles(h) = plot(ax,nan,nan,':','Color',[.45,.45,.45],'LineWidth',1);
                labels{h} = 'Wave + 180 deg';
            end
        end
    end
    leg = legend(legend_ax,handles,labels,'Interpreter','tex','Orientation','horizontal', ...
        'NumColumns',4,'Box','off','FontSize',opt.tick_size); leg.Layout.Tile = 'north';
    xlabel(tiles,'$\Delta x/\lambda$','Interpreter','latex','FontSize',opt.label_size);
    ylabel(tiles,'Phase lag (deg)','FontSize',opt.label_size);
    title(tiles,main_title,'FontSize',opt.label_size);
end

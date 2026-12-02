%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INTER-ROW PHASE: ALL SIX DOFs, INLINE AND STAGGERED
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run after computing interrow_results. No spectra are recomputed.
% One 2-by-3 figure per layout. Every eligible spacing/steepness is separate.
% Color = wavelength; marker = row pair; opacity = steepness.
% No averaging, horizontal jitter, or error bars.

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

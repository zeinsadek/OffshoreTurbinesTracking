%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OFFSHORE TURBINES: STD OF DYNAMICS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Looking at RMS/STD of motion across floating wind farm
% Code plots RMS of different degrees-of-freedom and saves matfile with all
% values, with units and normalized by wave-size

% Zein Sadek
% 1/25

clear; close all; clc;
addpath("/Users/zeinsadek/Documents/MATLAB/MatlabFunctions")
addpath("/Users/zeinsadek/Documents/MATLAB/colormaps")
addpath('/Users/zeinsadek/Documents/MATLAB/colormaps/slanCM')

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% IMPORT TRACKING
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Paths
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


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% WAVE INFORMATION AND NAMING CONVENTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Farm arrangements
farm_arrangements = {"Inline", "Staggered"};

% Wave forcing frequencies
forcing_frequencies.("LM5")  = 1.4273;
forcing_frequencies.("LM4")  = 1.6075;
forcing_frequencies.("LM33") = 1.7651;
forcing_frequencies.("LM3")  = 1.8617;
forcing_frequencies.("LM25") = 2.0402;
forcing_frequencies.("LM2")  = 2.2813;
% Wavelengths
wavelengths_from_string.("LM5")  = 5;
wavelengths_from_string.("LM4")  = 4;
wavelengths_from_string.("LM33") = (5 / 1.5);
wavelengths_from_string.("LM3")  = 3;
wavelengths_from_string.("LM25") = 2.5;
wavelengths_from_string.("LM2")  = 2;
% Steepnesses
steepesses_from_string.("AK12") = 0.12;
steepesses_from_string.("AK09") = 0.09;
steepesses_from_string.("AK06") = 0.06;


% Degrees of freedom to loop over
DOFs = {'x_kal', 'y_kal', 'z_kal', 'roll_kal', 'pitch_kal', 'yaw_kal'};
% Plotting nomenclature: DOF names
DOF_names.x_kal = 'Surge';
DOF_names.y_kal = 'Heave';
DOF_names.z_kal = 'Sway';
DOF_names.roll_kal = 'Roll';
DOF_names.pitch_kal = 'Pitch';
DOF_names.yaw_kal = 'Yaw';
% Plotting nomenclature: DOF symbols
DOF_symbs.x_kal = 'x';
DOF_symbs.y_kal = 'y';
DOF_symbs.z_kal = 'z';
DOF_symbs.roll_kal = '\phi';
DOF_symbs.pitch_kal = '\theta';
DOF_symbs.yaw_kal = '\psi';
% Types of motion
translations = {'x_kal', 'y_kal', 'z_kal'};
rotations = {'roll_kal', 'pitch_kal', 'yaw_kal'};


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING PROPERTIES AND CONSTANTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Wavelengths and steepnesses to loop over
wavelengths = [2,3,4,5];
wave_steepnesses = [0.06, 0.09, 0.12];

% Colors per row
% row_colors.Row1 = flipud(slanCM(45, 2 * length(farm_spacings)));
% row_colors.Row2 = flipud(slanCM(47, 2 * length(farm_spacings)));
% row_colors.Row3 = flipud(slanCM(34, 2 * length(farm_spacings)));
% row_colors.Row4 = flipud(slanCM(35, 2 * length(farm_spacings)));

row_colors.Row1 = flipud(slanCM('reds', 2 * length(farm_spacings)));
row_colors.Row2 = flipud(slanCM('greens', 2 * length(farm_spacings)));
row_colors.Row3 = flipud(slanCM('blues', 2 * length(farm_spacings)));
row_colors.Row4 = flipud(slanCM('purples', 2 * length(farm_spacings)));

% Scatter plot nomenclature
marker_size = 100;
steepness_alpha = [0.3, 0.6, 1];
wave_shapes = {'o', '^', 'square', 'pentagram'};


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% COMPUTE RMS OF EACH DOF: BOTH INLINE & STAGGERED
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; fprintf('Computing RMS...\n\n')
% Loop through farm arrangements
for a = 1:length(farm_arrangements)
    arrangement = farm_arrangements{a};

    % Loop through different farm spacings
    for s = 1:length(farm_spacings)
        farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
        caze = strcat("WT60_", farm_spacing, "_AG0");
        fprintf('%s: %s\n', arrangement, caze)
        
        % Get waves available for each case
        waves = fieldnames(full_tracking.(arrangement).(farm_spacing));
    
        % Loop through waves
        for w = 1:length(waves)
            wave = waves{w};
    
            % Loop through DOFs
            for d = 1:length(DOFs)
                DOF = DOFs{d};
    
                % Loop through turbines
                for t = 1:length(turbine_catalog.(arrangement).turbines)
    
                    % Compute standard deviation
                    signal = full_tracking.(arrangement).(farm_spacing).(wave)(t).(DOF);
                    % Statistical filter
                    % signal(abs(signal) > 1 * std(signal, 0, 'all', 'omitnan') + mean(signal, 'all', 'omitnan')) = nan;
                    % % Outlier removal
                    % signal = filloutliers(signal, 'spline');

                    %%% RMS
                    % deviations.(arrangement).(farm_spacing).(wave)(t).(DOF) = rms(signal, 'all', 'omitnan');

                    %%% Mean absolute fluctuation
                    deviations.(arrangement).(farm_spacing).(wave)(t).(DOF) = mean(abs(signal - mean(signal, 'all', 'omitnan')), 'all', 'omitnan');
                end
            end
        end
    end
    fprintf('\n')
end

% Save STD to matfile for book-keeping and later coupling analysis
% fprintf('\n')
% save_path = fullfile(tracking_path, 'StandardDeviations', sprintf('OffshoreTracking_FullSTD_SavitskyGolay_Cutoff_%1.0f.mat', harmonic_cutoff));
% fprintf('Saving Standard Deviations Data...\n')
% save(save_path, 'deviations')
% fprintf('Done Saving!\n\n')

% Only consider deviations from specific arrangement
deviations = deviations.(farm_arrangement);

clear s w d t a farm_spacing caze waves wave DOF save_path arrangement signal


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST WAVELENGTH
% LOOPED OVER ALL DOF
% CONSIDERING A SINGLE TURBINE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% % Which turbine to plot
% turbine = 9;
% row = turbineRow(turbine, farm_arrangement);
% colors = row_colors.(sprintf('Row%1.0f', row));
% 
% % Plotting
% clc; close all
% figure('color','white')
% % t = tiledlayout(2,3);
% t = tiledlayout(1,3);
% sgtitle(sprintf('%s Floating Wind Farm: Row %1.0f Normalized STD', farm_arrangement, row), 'Interpreter', 'latex')
% 
% % Loop through DOF
% % for d = 1:length(DOFs)
% for d = 4:length(DOFs)
%     DOF = DOFs{d};
% 
%     % Properly name DOF
%     name = DOF_names.(DOF);
%     symb = DOF_symbs.(DOF);
%     norm_symb = getDOFnormalization(DOF);
% 
%     % Plotting
%     h(d) = nexttile;
%     title(sprintf('%s ($%s$): $\\sigma_{%s} / %s$', name, symb, symb, norm_symb), 'interpreter', 'latex', 'fontsize', 14)
%     hold on 
% 
%     % Loop through farm spacings
%     for s = 1:length(farm_spacings)
%         farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
%         available_wave_cases = fieldnames(tracking.(farm_spacing));
% 
%         % Loop through wave steepesses
%         % for st = 1:length(wave_steepnesses)
%         for st = 1:3
%             wave_steepness = wave_steepnesses(st);
%             steep = compose('%02d', round(100 * wave_steepness));
% 
%             % Loop through wavelengths
%             for w = 1:length(wavelengths)
%                 wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];
% 
%                 % Check that wave case is available in tracking data
%                 if ismember(wave, available_wave_cases)
% 
%                     % Normalizations
%                     if ismember(DOF, translations)
%                         amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
%                         normalization = amplitude;
%                     elseif ismember(DOF, rotations)
%                         normalization = wave_steepness;
%                     end
% 
%                     % Convert rotations into rad
%                     if ismember(DOF, rotations)
%                         scatter(wavelengths(w), deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
%                                 'Marker', wave_shapes{w}, ...
%                                 'MarkerFaceColor', colors(s,:), ...
%                                 'MarkerFaceAlpha', steepness_alpha(st), ...
%                                 'HandleVisibility','off');
% 
%                         tmpX(w) = wavelengths(w);
%                         tmpY(w) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;
% 
%                     % Leave translations as is
%                     else
%                         scatter(wavelengths(w), deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
%                                 'Marker', wave_shapes{w}, ...
%                                 'MarkerFaceColor', colors(s,:), ...
%                                 'MarkerFaceAlpha', steepness_alpha(st), ...
%                                 'HandleVisibility','off');
% 
%                         tmpX(w) = wavelengths(w);
%                         tmpY(w) = deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization;
%                     end
%                 end
%             end
% 
%             P = plot(tmpX, tmpY, 'color', colors(s,:), 'linewidth', 1, 'HandleVisibility', 'off');
%             P.Color(4) = steepness_alpha(st);
% 
%         end
%     end
% 
%     % Legend
%     if d == 1
%         % Legend for color
%         for s = 1:length(farm_spacings)
%             plot(nan, nan, 'Color', colors(s,:), 'linewidth', 3, ...
%                 'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(s)), 'HandleVisibility', 'on')
%         end
% 
%         % White space
%         plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
%         plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
% 
%         % Legend for marker shape
%         for w = 1:length(wavelengths)
%             scatter(nan, nan, marker_size, wave_shapes{w}, 'black', 'filled', 'HandleVisibility', 'on', ...
%                     'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(w)))
%         end
% 
%         % White space
%         plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
%         plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
% 
%         % Legend for marker alpha
%         for st = 1:length(wave_steepnesses)
%             scatter(nan, nan, marker_size, 'o', 'black', 'filled', 'HandleVisibility', 'on', ...
%                     'markerfacealpha', steepness_alpha(st), ...
%                     'Displayname', sprintf('$ak = %1.2f$', wave_steepnesses(st)))
%         end
% 
%         leg = legend('interpreter', 'latex', 'box', 'off');
%         leg.Layout.Tile = 'east';
%     end
%     hold off
%     xticks(2:1:5)
% end
% xlabel(t, '$\lambda / D$', 'Interpreter','latex')
% linkaxes(h, 'xy')
% xlim([1.5, 5.5])
% ylim([0, 2.2])
% 
% clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing tmpX tmpY P
% clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases





%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST AMPLITUDE
% LOOPED OVER ALL DOF
% CONSIDERING A SINGLE TURBINE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Which turbine to plot
turbine = 5;
row = turbineRow(turbine, farm_arrangement);
colors = row_colors.(sprintf('Row%1.0f', row));

% Plotting
clc; close all
figure('color','white')
t = tiledlayout(2,3);
sgtitle(sprintf('%s Floating Wind Farm: Row %1.0f Normalized STD', farm_arrangement, row), 'Interpreter', 'latex')

% Loop through DOF
for d = 1:length(DOFs)
    DOF = DOFs{d};
    
    % Properly name DOF
    name = DOF_names.(DOF);
    symb = DOF_symbs.(DOF);
    norm_symb = getDOFnormalization(DOF);
   
    % Plotting
    h(d) = nexttile;
    title(sprintf('%s ($%s$): $\\sigma_{%s} / %s$', name, symb, symb, norm_symb), 'interpreter', 'latex', 'fontsize', 14)
    hold on 

    % c = 1;
    % Loop through farm spacings
    for s = 1:length(farm_spacings)
        farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
        available_wave_cases = fieldnames(tracking.(farm_spacing));

        % Loop through wave steepesses
        % for st = 1:length(wave_steepnesses)
        for st = 1:3
            wave_steepness = wave_steepnesses(st);
            steep = compose('%02d', round(100 * wave_steepness));

            % Loop through wavelengths
            for w = 1:length(wavelengths)
                wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];

                % Check that wave case is available in tracking data
                if ismember(wave, available_wave_cases)
    
                    % Normalizations
                    if ismember(DOF, translations)
                        amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                        % normalization = amplitude;
                        normalization = 1;
                    elseif ismember(DOF, rotations)
                        amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                        % normalization = wave_steepness;
                        normalization = 1;
                    end
    
                    % Convert rotations into rad
                    if ismember(DOF, rotations)
                        scatter(wavelengths(w), deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = amplitude / 0.15;
                        tmpY(w) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;

                        % c = c + 1;
    
                    % Leave translations as is
                    else
                        scatter(wavelengths(w), deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = amplitude / 0.15;
                        tmpY(w) = deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization;

                        % c = c + 1;
                    end
                end
            end
            
            % P = plot(tmpX, tmpY, 'color', colors(s,:), 'linewidth', 1, 'HandleVisibility', 'off');
            % P.Color(4) = steepness_alpha(st);

        end
    end

    

    % Legend
    if d == 1
        % Legend for color
        for s = 1:length(farm_spacings)
            plot(nan, nan, 'Color', colors(s,:), 'linewidth', 3, ...
                'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(s)), 'HandleVisibility', 'on')
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker shape
        for w = 1:length(wavelengths)
            scatter(nan, nan, marker_size, wave_shapes{w}, 'black', 'filled', 'HandleVisibility', 'on', ...
                    'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(w)))
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker alpha
        for st = 1:length(wave_steepnesses)
            scatter(nan, nan, marker_size, 'o', 'black', 'filled', 'HandleVisibility', 'on', ...
                    'markerfacealpha', steepness_alpha(st), ...
                    'Displayname', sprintf('$ak = %1.2f$', wave_steepnesses(st)))
        end

        leg = legend('interpreter', 'latex', 'box', 'off');
        leg.Layout.Tile = 'east';
    end
    hold off
    % xticks(2:1:5)
end
xlabel(t, '$a / D$', 'Interpreter','latex')
linkaxes(h, 'x')

linkaxes(h(1:3), 'y')
linkaxes(h(4:6), 'y')
% xlim([1.5, 5.5])
% xlim([0, 0.1])
% ylim([0, 2.2])

clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing tmpX tmpY P
clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases







%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: SANDBOXING
% ROTATIONS PLOTTED AGAINST WAVELENGTH
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tickFontSize = 8;
labelFontSize = 10;



centers = [3,5,8,10];
% centers = 1:12;

marker_size = 50;

% Plotting
clc; close all
fig = figure('color', 'white', 'units', 'centimeters', 'Position', [10, 10, 16, 4]);
t = tiledlayout(1, 3, 'padding', 'tight', 'tilespacing', 'tight');

% Loop through DOF
c = 1;
for d = 4:length(DOFs)
    DOF = DOFs{d};
    
    % Properly name DOF
    name = DOF_names.(DOF);
    symb = DOF_symbs.(DOF);
   
    % Plotting
    h(c) = nexttile;
    title(sprintf('%s ($%s$)', name, symb), 'interpreter', 'latex', 'fontsize', labelFontSize)
    set(h(c), 'FontSize', tickFontSize)
    set(h(c), 'TickLabelInterpreter', 'latex');
    hold on 

    % Collect values by turbine row and wavelength
    % Average across wave steepnesses and farm spacings
    row_wavelength_values = cell(4, length(wavelengths));

    % SX50 extra wavelengths: collect by row and wavelength
    extra_wavelengths_char = {'LM25', 'LM33'};
    extra_wavelengths_num = [2.5, (5/1.5)];

    extra_row_wavelength_values = cell(4, length(extra_wavelengths_num));

    % Loop through farm spacings
    for s = 1:length(farm_spacings)
        farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
        available_wave_cases = fieldnames(tracking.(farm_spacing));

        % Loop through wave steepesses
        wave_counter = 1;
        for st = 1:length(wave_steepnesses)
            wave_steepness = wave_steepnesses(st);
            steep = compose('%02d', round(100 * wave_steepness));

            % Loop through wavelengths
            for w = 1:length(wavelengths)
                wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];

                % Check that wave case is available in tracking data
                if ismember(wave, available_wave_cases)
    
                    % Normalizations
                    amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                    % normalization = wave_steepness;
                    normalization = 1;
    
                    % Convert rotations into rad
                    if ismember(DOF, rotations)

                        for tt = 1:length(centers)
                            turbine = centers(tt);

                            row = turbineRow(turbine, farm_arrangement);
                            colors = row_colors.(sprintf('Row%1.0f', row));

                            % scatter(wavelengths(w), deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                            %         'Marker', wave_shapes{w}, ...
                            %         'MarkerFaceColor', colors(s,:), ...
                            %         'MarkerFaceAlpha', steepness_alpha(st), ...
                            %         'HandleVisibility','off');

                            scatter(wavelengths(w), deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                    'Marker', 'o', ...
                                    'MarkerFaceColor', colors(s,:), ...
                                    'MarkerFaceAlpha', 0.5, ...
                                    'HandleVisibility','off');
    
                            tmpY(wave_counter) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;
                            
                            % Collect values for this turbine row and wavelength
                            row_wavelength_values{row,w}(end+1) = tmpY(wave_counter);

                            wave_counter = wave_counter + 1;
                        end
                    end
                end
            end



            %%% SX50 extra wavelength cases
            extra_wavelengths_char = {'LM25', 'LM33'};
            extra_wavelengths_num = [2.5, (5/1.5)];

            if strcmp(farm_spacing, 'SX50')
                for j = 1:length(extra_wavelengths_num)

                    wave = [extra_wavelengths_char{j}, '_AK', steep{1}];

                    % Check that wave case is available in tracking data
                    if ismember(wave, available_wave_cases)
        
                        % Normalizations
                        amplitude = (wave_steepness * extra_wavelengths_num(j) * 0.15) / (2 * pi);
                        % normalization = wave_steepness;
                        normalization = 1;
        
                        % Convert rotations into rad
                        if ismember(DOF, rotations)
    
                            for tt = 1:length(centers)
                                turbine = centers(tt);
    
                                row = turbineRow(turbine, farm_arrangement);
                                colors = row_colors.(sprintf('Row%1.0f', row));
    
                                scatter(extra_wavelengths_num(j), deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                        'Marker', 'o', ...
                                        'MarkerFaceColor', colors(s,:), ...
                                        'MarkerFaceAlpha', 0.5, ...
                                        'HandleVisibility','off');

                                % Collect values for this row and extra wavelength
                                value = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;

                                extra_row_wavelength_values{row,j}(end+1) = value;
                            end
                        end
                    end
                end
            end
        end
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % CONDITIONAL MEANS BY ROW AND WAVELENGTH
    % ALL WAVE STEEPNESSES AND FARM SPACINGS
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    row_wavelength_mean = nan(4, length(wavelengths));

    % Different marker shapes identify turbine rows
    row_mean_shapes = {'o', 's', '^', 'd'};

    % Small horizontal offsets separate the four row means
    % Set to zeros(1,4) to plot at the exact wavelengths
    row_offsets = [-0.09, -0.03, 0.03, 0.09];

    for rr = 1:4
        for w = 1:length(wavelengths)

            values = row_wavelength_values{rr,w};
            values = values(isfinite(values));

            if ~isempty(values)
                row_wavelength_mean(rr,w) = mean(values);
            end
        end

        % Plot after all individual scatters
        valid = isfinite(row_wavelength_mean(rr,:));

        if any(valid)
            scatter(wavelengths(valid) + row_offsets(rr), ...
                    row_wavelength_mean(rr,valid), ...
                    1 * marker_size, 'filled', ...
                    'Marker', row_mean_shapes{rr}, ...
                    'MarkerFaceColor', 'black', ...
                    'MarkerEdgeColor', 'white', ...
                    'LineWidth', 0.1, ...
                    'DisplayName', sprintf('Row %1.0f', rr));
        end
    end


    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % CONDITIONAL MEANS: SX50 EXTRA WAVELENGTHS
    % EACH ROW; ALL AVAILABLE WAVE STEEPNESSES
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    extra_row_wavelength_mean = nan(4, length(extra_wavelengths_num));

    % Match the main-wavelength mean markers
    row_mean_shapes = {'o', 's', '^', 'd'};
    row_offsets = [-0.09, -0.03, 0.03, 0.09];

    for rr = 1:4
        for j = 1:length(extra_wavelengths_num)

            values = extra_row_wavelength_values{rr,j};
            values = values(isfinite(values));

            if ~isempty(values)
                extra_row_wavelength_mean(rr,j) = mean(values);
            end
        end

        % Overlay means after all individual scatters
        valid = isfinite(extra_row_wavelength_mean(rr,:));

        if any(valid)
            scatter(extra_wavelengths_num(valid) + row_offsets(rr), ...
                    extra_row_wavelength_mean(rr,valid), ...
                    1 * marker_size, 'filled', ...
                    'Marker', row_mean_shapes{rr}, ...
                    'MarkerFaceColor', 'black', ...
                    'MarkerEdgeColor', 'white', ...
                    'LineWidth', 0.1, ...
                    'HandleVisibility', 'off');
        end
    end


    if c == 1
        % leg = legend('Location', 'northwest', 'Box', 'off', 'interpreter', 'latex', 'fontsize', tickFontSize, 'orientation', 'horizontal');
        % leg.Layout.Tile = 'north';
        legend('Location', 'northwest', 'Box', 'off', 'interpreter', 'latex', 'fontsize', tickFontSize, 'orientation', 'vertical');
    end

    if c ~= 1
        yticklabels({})
    end

    c = c + 1;

    hold off
    box on
    xlim([1.5, 5.5])
    ylim([-0.02, 0.22])

    % yscale('log')
end
xlabel(t, '$\lambda \mathbin{/} D$', 'Interpreter','latex', 'fontsize', labelFontSize)
ylabel(t, "$\eta^{'}$ [rad]", 'Interpreter','latex', 'fontsize', labelFontSize)
linkaxes(h, 'x')

linkaxes(h(1:3), 'y')
% linkaxes(h(4:6), 'y')
% xlim([1.5, 5.5])
% xlim([0, 0.1])
% ylim([0, 2.2])

% clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing tmpX tmpY P
% clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases





%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: MOTION RMS HEATMAP
% FIXED WAVELENGTH AND TURBINE
% STREAMWISE SPACING AGAINST WAVE STEEPNESS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; close all

% Select wavelength and turbine
selected_wavelength = 5;       % lambda / D; also supports 2.5 and 5/1.5
selected_turbine = centers(1);

selected_row = turbineRow(selected_turbine, farm_arrangement);

% Wave case naming
if abs(selected_wavelength - 2.5) < 1e-6
    wave_prefix = 'LM25';
elseif abs(selected_wavelength - (5/1.5)) < 1e-6
    wave_prefix = 'LM33';
else
    wave_prefix = ['LM', num2str(selected_wavelength)];
end

% Plot settings
labelFontSize = 12;
tickFontSize = 10;

% Sort conditions for plotting
spacing_values = sort(farm_spacings);
steepness_values = sort(wave_steepnesses);

% Select DOFs
DOF_indices = 4:length(DOFs);

% Store the plotted values
rms_heatmaps = struct();

% Plotting
figure('color', 'white')
t = tiledlayout(1, length(DOF_indices), ...
                'TileSpacing', 'compact', ...
                'Padding', 'compact');

sgtitle(sprintf(['%s Floating Wind Farm: Turbine %1.0f (Row %1.0f), ', ...
                 '$\\lambda / D = %1.2f$'], ...
                 farm_arrangement, selected_turbine, selected_row, ...
                 selected_wavelength), ...
        'Interpreter', 'latex');

% Loop through DOF
for d = 1:length(DOF_indices)
    DOF = DOFs{DOF_indices(d)};

    % Properly name DOF
    name = DOF_names.(DOF);
    symb = DOF_symbs.(DOF);

    % Rows: wave steepness; columns: farm spacing
    rms_values = nan(length(steepness_values), length(spacing_values));

    % Loop through farm spacings
    for s = 1:length(spacing_values)
        farm_spacing = ['SX', num2str(round(spacing_values(s) * 10))];

        % Check that farm spacing is available
        if ~isfield(deviations, farm_spacing)
            continue
        end

        available_wave_cases = fieldnames(deviations.(farm_spacing));

        % Loop through wave steepnesses
        for st = 1:length(steepness_values)
            wave_steepness = steepness_values(st);
            steep = compose('%02d', round(100 * wave_steepness));

            wave = [wave_prefix, '_AK', steep{1}];

            % Check that wave case is available
            if ismember(wave, available_wave_cases)

                value = deviations.(farm_spacing).(wave)(selected_turbine).(DOF);

                % Convert rotations into rad
                if ismember(DOF, rotations)
                    value = deg2rad(value);
                end

                if isfinite(value)
                    rms_values(st,s) = value;
                end
            end
        end
    end

    % Store values for later inspection
    rms_heatmaps.(DOF) = rms_values;

    % Plotting
    ax = nexttile;
    hold on

    % Use equally spaced cells with the actual conditions as tick labels
    im = imagesc(ax, 1:length(spacing_values), ...
                     1:length(steepness_values), rms_values);

    % Missing cases appear grey
    im.AlphaData = isfinite(rms_values);
    ax.Color = [0.9, 0.9, 0.9];
    ax.YDir = 'normal';

    colormap(ax, slanCM('YlGnBu'))
    cb = colorbar;
    clim([0, inf])

    if ismember(DOF, rotations)
        cb.Label.String = 'RMS fluctuation (rad)';
    else
        cb.Label.String = 'RMS fluctuation (native units)';
    end

    title(sprintf('%s ($%s$)', name, symb), ...
          'Interpreter', 'latex', 'FontSize', 14)

    xticks(1:length(spacing_values))
    xticklabels(compose('%1.1f', spacing_values))

    yticks(1:length(steepness_values))
    yticklabels(compose('%1.2f', steepness_values))

    xlim([0.5, length(spacing_values) + 0.5])
    ylim([0.5, length(steepness_values) + 0.5])

    set(ax, 'FontSize', tickFontSize, 'Layer', 'top', 'ticklabelinterpreter', 'latex')
    

    % Display the RMS value within each cell
    color_limits = clim(ax);

    for s = 1:length(spacing_values)
        for st = 1:length(steepness_values)

            value = rms_values(st,s);

            if isfinite(value)

                % White text on darker cells; black on lighter cells
                text_color = 'black';
                if value < mean(color_limits)
                    text_color = 'white';
                end

                % text(s, st, sprintf('%1.3g', value), ...
                %      'HorizontalAlignment', 'center', ...
                %      'VerticalAlignment', 'middle', ...
                %      'Color', text_color, ...
                %      'FontSize', tickFontSize);
            else
                % text(s, st, '--', ...
                %      'HorizontalAlignment', 'center', ...
                %      'VerticalAlignment', 'middle', ...
                %      'Color', [0.4, 0.4, 0.4], ...
                %      'FontSize', tickFontSize);
            end
        end
    end

    hold off
    box on
end

xlabel(t, '$S_x / D$', ...
       'Interpreter', 'latex', 'FontSize', labelFontSize)

ylabel(t, '$ak$', ...
       'Interpreter', 'latex', 'FontSize', labelFontSize)




















%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST AMPLITUDE
% LOOPED OVER ALL DOF
% CONSIDERING ALL TURBINES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Plotting
clc; close all
figure('color','white')
t = tiledlayout(2,3);

% Loop through DOF
for d = 1:length(DOFs)
    DOF = DOFs{d};
    
    % Properly name DOF
    name = DOF_names.(DOF);
    symb = DOF_symbs.(DOF);
    norm_symb = getDOFnormalization(DOF);
   
    % Plotting
    h(d) = nexttile;
    title(sprintf('%s ($%s$): $\\sigma_{%s}$', name, symb, symb), 'interpreter', 'latex', 'fontsize', 14)
    hold on 

    % for turbine = 1:12
    for turbine = 1:3
        row = turbineRow(turbine, farm_arrangement);
        colors = row_colors.(sprintf('Row%1.0f', row));

        % Loop through farm spacings
        for s = 1:length(farm_spacings)
            farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
            available_wave_cases = fieldnames(tracking.(farm_spacing));
    
            % Loop through wave steepesses
            % for st = 1:length(wave_steepnesses)
            % for st = 1:3
            for st = 1:3
                wave_steepness = wave_steepnesses(st);
                steep = compose('%02d', round(100 * wave_steepness));
    
                % Loop through wavelengths
                if strcmp(farm_spacing, 'SX50')
                    wavelengths = [2, 2.5, 3.33, 4, 5];
                    wave_shapes = {'o', '^', 'square', 'pentagram', '<', '>'};
                else
                    wavelengths = [2,3,4,5];
                    wave_shapes = {'o', '^', 'square', 'pentagram'};
                end

                for w = 1:length(wavelengths)

                    if strcmp(farm_spacing, 'SX50')
                        if wavelengths(w) == 2.5
                            wave = ['LM25_AK', steep{1}];
                        elseif wavelengths(w) == 3.33
                            wave = ['LM33_AK', steep{1}];
                        else
                            wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];
                        end
                    else
                        wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];
                    end
    
                    % Check that wave case is available in tracking data
                    if ismember(wave, available_wave_cases)
        
                        % Normalizations
                        if ismember(DOF, translations)
                            amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                            % amplitude = wavelengths(w) * 0.15;
                            % normalization = amplitude;
                            normalization = 1;
                        elseif ismember(DOF, rotations)
                            amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                            % amplitude = wavelengths(w) * 0.15;
                            % normalization = wave_steepness;
                            normalization = 1;
                        end
        
                        % Convert rotations into rad
                        if ismember(DOF, rotations)
                            scatter(amplitude / 0.15, deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                    'Marker', wave_shapes{w}, ...
                                    'MarkerFaceColor', colors(s,:), ...
                                    'MarkerFaceAlpha', steepness_alpha(st), ...
                                    'HandleVisibility','off');
    
                            tmpX(w) = amplitude / 0.15;
                            tmpY(w) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;
        
                        % Leave translations as is
                        else
                            scatter(amplitude / 0.15, deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
                                    'Marker', wave_shapes{w}, ...
                                    'MarkerFaceColor', colors(s,:), ...
                                    'MarkerFaceAlpha', steepness_alpha(st), ...
                                    'HandleVisibility','off');
    
                            tmpX(w) = amplitude / 0.15;
                            tmpY(w) = deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization;
                        end
                    end
                end
                
                % P = plot(tmpX, tmpY, 'color', colors(s,:), 'linewidth', 1, 'HandleVisibility', 'off');
                % P.Color(4) = steepness_alpha(st);
    
            end
        end
    end

    % Legend
    if d == 1
        % Legend for color
        for s = 1:length(farm_spacings)
            plot(nan, nan, 'Color', colors(s,:), 'linewidth', 3, ...
                'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(s)), 'HandleVisibility', 'on')
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker shape
        for w = 1:length(wavelengths)
            scatter(nan, nan, marker_size, wave_shapes{w}, 'black', 'filled', 'HandleVisibility', 'on', ...
                    'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(w)))
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker alpha
        for st = 1:length(wave_steepnesses)
            scatter(nan, nan, marker_size, 'o', 'black', 'filled', 'HandleVisibility', 'on', ...
                    'markerfacealpha', steepness_alpha(st), ...
                    'Displayname', sprintf('$ak = %1.2f$', wave_steepnesses(st)))
        end

        leg = legend('interpreter', 'latex', 'box', 'off');
        leg.Layout.Tile = 'east';
    end
    hold off
    % xticks(2:1:5)
end
xlabel(t, '$a / D$', 'Interpreter','latex')
linkaxes(h, 'x')
linkaxes(h(1:3), 'y')
linkaxes(h(4:6), 'y')

% xlim([1.5, 5.5])
% xlim([0, 0.1])
% ylim([0, 2.2])

clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing tmpX tmpY P
clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases









%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST HARMONIC RATIO
% LOOPED OVER ALL DOF
% CONSIDERING A SINGLE TURBINE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Which turbine to plot
turbine = 3;
row = turbineRow(turbine, farm_arrangement);
colors = row_colors.(sprintf('Row%1.0f', row));

% Plotting
clc; close all
figure('color','white')
t = tiledlayout(2,3);
sgtitle(sprintf('%s Floating Wind Farm: Row %1.0f Normalized STD', farm_arrangement, row), 'Interpreter', 'latex')

% Loop through DOF
for d = 1:length(DOFs)
    DOF = DOFs{d};
    
    % Properly name DOF
    name = DOF_names.(DOF);
    symb = DOF_symbs.(DOF);
    norm_symb = getDOFnormalization(DOF);
   
    % Plotting
    h(d) = nexttile;
    title(sprintf('%s: $\\sigma_{%s} / %s$', name, symb, norm_symb), 'interpreter', 'latex', 'fontsize', 14)
    hold on 

    % Loop through farm spacings
    for s = 1:length(farm_spacings)
        farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
        available_wave_cases = fieldnames(tracking.(farm_spacing));

        % Loop through wave steepesses
        % for st = 1:length(wave_steepnesses)
        for st = 1:3
            wave_steepness = wave_steepnesses(st);
            steep = compose('%02d', round(100 * wave_steepness));

            % Loop through wavelengths
            for w = 1:length(wavelengths)
                wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];

                % Check that wave case is available in tracking data
                if ismember(wave, available_wave_cases)
                    harmonic_ratio = farm_spacings(s) / wavelengths(w);
    
                    % Normalizations
                    if ismember(DOF, translations)
                        amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                        % normalization = amplitude;
                        normalization = 1;
                    elseif ismember(DOF, rotations)
                        % normalization = wave_steepness;
                        normalization = 1;
                    end
    
                    % Convert rotations into rad
                    if ismember(DOF, rotations)
                        scatter(harmonic_ratio, deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = harmonic_ratio;
                        tmpY(w) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;
    
                    % Leave translations as is
                    else
                        scatter(harmonic_ratio, deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = harmonic_ratio;
                        tmpY(w) = deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization;
                    end
                end
            end

            % Connect the dots
            plot(tmpX, tmpY, 'color', colors(s,:), 'linewidth', 1, 'HandleVisibility', 'off')
        end
    end

    % Legend
    if d == 1
        % Legend for color
        for s = 1:length(farm_spacings)
            plot(nan, nan, 'Color', colors(s,:), 'linewidth', 3, ...
                'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(s)), 'HandleVisibility', 'on')
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker shape
        for w = 1:length(wavelengths)
            scatter(nan, nan, marker_size, wave_shapes{w}, 'black', 'filled', 'HandleVisibility', 'on', ...
                    'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(w)))
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker alpha
        for st = 1:length(wave_steepnesses)
            scatter(nan, nan, marker_size, 'o', 'black', 'filled', 'HandleVisibility', 'on', ...
                    'markerfacealpha', steepness_alpha(st), ...
                    'Displayname', sprintf('$ak = %1.2f$', wave_steepnesses(st)))
        end

        leg = legend('interpreter', 'latex', 'box', 'off');
        leg.Layout.Tile = 'east';
    end
    hold off
end
xlabel(t, '$S_x / \lambda$', 'Interpreter','latex')
linkaxes(h, 'x')
linkaxes(h(1:3), 'y')
linkaxes(h(4:6), 'y')
xlim([0.5, 2.6])
% ylim([0, 1.5])

clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing 
clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases



%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST HARMONIC RATIO
% LOOPED OVER ALL DOF
% CONSIDERING ALL TURBINES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Which turbine to plot

% Plotting
clc; close all
figure('color','white')
t = tiledlayout(2,3);
% sgtitle(sprintf('%s Floating Wind Farm: Row %1.0f Normalized STD', farm_arrangement, row), 'Interpreter', 'latex')

% Loop through DOF
for d = 1:length(DOFs)
    DOF = DOFs{d};
    
    % Properly name DOF
    name = DOF_names.(DOF);
    symb = DOF_symbs.(DOF);
    norm_symb = getDOFnormalization(DOF);
   
    % Plotting
    h(d) = nexttile;
    title(sprintf('%s: $\\sigma_{%s} / %s$', name, symb, norm_symb), 'interpreter', 'latex', 'fontsize', 14)
    hold on 

    for turbine = 1:12
        row = turbineRow(turbine, farm_arrangement);
        colors = row_colors.(sprintf('Row%1.0f', row));
        
        % Loop through farm spacings
        for s = 1:length(farm_spacings)
            farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
            available_wave_cases = fieldnames(tracking.(farm_spacing));
    
            % Loop through wave steepesses
            % for st = 1:length(wave_steepnesses)
            for st = 3
                wave_steepness = wave_steepnesses(st);
                steep = compose('%02d', round(100 * wave_steepness));
    
                % Loop through wavelengths
                for w = 1:length(wavelengths)
                    wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];
    
                    % Check that wave case is available in tracking data
                    if ismember(wave, available_wave_cases)
                        harmonic_ratio = farm_spacings(s) / wavelengths(w);
        
                        % Normalizations
                        if ismember(DOF, translations)
                            amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                            % normalization = amplitude;
                            normalization = 1;
                        elseif ismember(DOF, rotations)
                            % normalization = wave_steepness;
                            normalization = 1;
                        end
        
                        % Convert rotations into rad
                        if ismember(DOF, rotations)
                            scatter(harmonic_ratio, deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                    'Marker', wave_shapes{w}, ...
                                    'MarkerFaceColor', colors(s,:), ...
                                    'MarkerFaceAlpha', steepness_alpha(st), ...
                                    'HandleVisibility','off');
    
                            tmpX(w) = harmonic_ratio;
                            tmpY(w) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;
        
                        % Leave translations as is
                        else
                            scatter(harmonic_ratio, deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
                                    'Marker', wave_shapes{w}, ...
                                    'MarkerFaceColor', colors(s,:), ...
                                    'MarkerFaceAlpha', steepness_alpha(st), ...
                                    'HandleVisibility','off');
    
                            tmpX(w) = harmonic_ratio;
                            tmpY(w) = deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization;
                        end
                    end
                end
    
                % Connect the dots
                plot(tmpX, tmpY, 'color', colors(s,:), 'linewidth', 1, 'HandleVisibility', 'off')
            end
        end
    end

    % Legend
    if d == 1
        % Legend for color
        for s = 1:length(farm_spacings)
            plot(nan, nan, 'Color', colors(s,:), 'linewidth', 3, ...
                'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(s)), 'HandleVisibility', 'on')
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker shape
        for w = 1:length(wavelengths)
            scatter(nan, nan, marker_size, wave_shapes{w}, 'black', 'filled', 'HandleVisibility', 'on', ...
                    'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(w)))
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker alpha
        for st = 1:length(wave_steepnesses)
            scatter(nan, nan, marker_size, 'o', 'black', 'filled', 'HandleVisibility', 'on', ...
                    'markerfacealpha', steepness_alpha(st), ...
                    'Displayname', sprintf('$ak = %1.2f$', wave_steepnesses(st)))
        end

        leg = legend('interpreter', 'latex', 'box', 'off');
        leg.Layout.Tile = 'east';
    end
    hold off
end
xlabel(t, '$S_x / \lambda$', 'Interpreter','latex')
linkaxes(h, 'x')
linkaxes(h(1:3), 'y')
linkaxes(h(4:6), 'y')
xlim([0.5, 2.6])
% ylim([0, 1.5])

clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing 
clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases




%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST AMPLITUDE
% LOOPED OVER ALL DOF
% CONSIDERING A SINGLE TURBINE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Which turbine to plot
turbine = 9;
row = turbineRow(turbine, farm_arrangement);
colors = row_colors.(sprintf('Row%1.0f', row));

% Plotting
clc; close all
figure('color','white')
t = tiledlayout(2,3);
sgtitle(sprintf('%s Floating Wind Farm: Row %1.0f Normalized STD', farm_arrangement, row), 'Interpreter', 'latex')

% Loop through DOF
for d = 1:length(DOFs)
    DOF = DOFs{d};
    
    % Properly name DOF
    name = DOF_names.(DOF);
    symb = DOF_symbs.(DOF);
    norm_symb = getDOFnormalization(DOF);
   
    % Plotting
    h(d) = nexttile;
    title(sprintf('%s: $\\sigma_{%s} / %s$', name, symb, norm_symb), 'interpreter', 'latex', 'fontsize', 14)
    hold on 

    % Loop through farm spacings
    for s = 1:length(farm_spacings)
        farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
        available_wave_cases = fieldnames(tracking.(farm_spacing));

        % Loop through wave steepesses
        % for st = 1:length(wave_steepnesses)
        for st = 3
            wave_steepness = wave_steepnesses(st);
            steep = compose('%02d', round(100 * wave_steepness));

            % Loop through wavelengths
            for w = 1:length(wavelengths)
                wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];

                % Check that wave case is available in tracking data
                if ismember(wave, available_wave_cases)
                    harmonic_ratio = farm_spacings(s) / wavelengths(w);
    
                    % Normalizations
                    if ismember(DOF, translations)
                        amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                        normalization = 1;
                    elseif ismember(DOF, rotations)
                        normalization = 1;
                    end
    
                    % Convert rotations into rad
                    if ismember(DOF, rotations)
                        scatter(amplitude, deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = amplitude;
                        tmpY(w) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;
    
                    % Leave translations as is
                    else
                        scatter(amplitude, deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = amplitude;
                        tmpY(w) = deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization;
                    end
                end
            end

            % Connect the dots
            plot(tmpX, tmpY, 'color', colors(s,:), 'linewidth', 1, 'HandleVisibility', 'off')
        end
    end

    % Legend
    if d == 1
        % Legend for color
        for s = 1:length(farm_spacings)
            plot(nan, nan, 'Color', colors(s,:), 'linewidth', 3, ...
                'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(s)), 'HandleVisibility', 'on')
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker shape
        for w = 1:length(wavelengths)
            scatter(nan, nan, marker_size, wave_shapes{w}, 'black', 'filled', 'HandleVisibility', 'on', ...
                    'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(w)))
        end

        % White space
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')
        plot(nan, nan, 'color', 'white', 'HandleVisibility', 'on', 'displayname', '')

        % Legend for marker alpha
        for st = 1:length(wave_steepnesses)
            scatter(nan, nan, marker_size, 'o', 'black', 'filled', 'HandleVisibility', 'on', ...
                    'markerfacealpha', steepness_alpha(st), ...
                    'Displayname', sprintf('$ak = %1.2f$', wave_steepnesses(st)))
        end

        leg = legend('interpreter', 'latex', 'box', 'off');
        leg.Layout.Tile = 'east';
    end
    hold off
end
xlabel(t, '$S_x / \lambda$', 'Interpreter','latex')
% linkaxes(h, 'xy')
% xlim([0.5, 2.6])
% ylim([0, 1.5])

clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing 
clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases




%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST WAVELENGTH
% LOOPED OVER ALL CENTER TURBINES
% CONSIDERING A SINGLE DOF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Which DOF to plot
DOF = 'yaw_kal';
name = DOF_names.(DOF);
symb = DOF_symbs.(DOF);
norm_symb = getDOFnormalization(DOF);

% Plotting
clc; close all
figure('color','white')
t = tiledlayout(1,length(centers) + 1);
sgtitle(sprintf('%s Floating Wind Farm %s ($%s$) Normalized STD: $\\sigma_{%s} / %s$', farm_arrangement, name, DOF_symbs.(DOF), symb, norm_symb), 'interpreter', 'latex', 'fontsize', 14)

% Loop through center turbines
for c = 1:length(centers)
    
    % Get turbine
    turbine = centers(c);
    colors = row_colors.(sprintf('Row%1.0f', c));
    
    % Plotting
    h(c) = nexttile;
    title(sprintf('Row %1.0f', c))
    hold on 

    % Loop through farm spacings
    for s = 1:length(farm_spacings)
        farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
        available_wave_cases = fieldnames(tracking.(farm_spacing));

        % Loop through wave steepnesses
        for st = 1:length(wave_steepnesses)
            wave_steepness = wave_steepnesses(st);
            steep = compose('%02d', round(100 * wave_steepness));
        
            % Loop through wavelengths
            for w = 1:length(wavelengths)
                wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];

                % Check that wave case is available in tracking data
                if ismember(wave, available_wave_cases)

                    % Normalizations
                    if ismember(DOF, translations)
                        amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                        normalization = amplitude;
            
                    elseif ismember(DOF, rotations)
                        normalization = wave_steepness;
                    end
    
                    % Convert rotations into rad
                    if ismember(DOF, rotations)
                        scatter(wavelengths(w), deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = wavelengths(w);
                        tmpY(w) = deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization;
    
                    % Leave translations as is
                    else
                        scatter(wavelengths(w), deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');

                        tmpX(w) = wavelengths(w);
                        tmpY(w) = deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization;
                    end
                end
            end

            % Connect the dots
            plot(tmpX, tmpY, 'color', colors(s,:), 'linewidth', 1, 'HandleVisibility', 'off')
        end
    end

    % Legend for each plot showing colors
    for ss = 1:length(farm_spacings)
        plot(nan, nan, 'Color', colors(ss,:), 'linewidth', 3, ...
            'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(ss)), 'HandleVisibility', 'on')
    end
    legend('Interpreter', 'latex', 'box', 'off', 'location', 'northwest', 'fontsize', 6)
    hold off
    xticks(2:1:5)
    xlim([1.5, 5.5])
    ylim([0, 2.5])
end

% Generate outside legend for marker shape and transparency
axLeg = nexttile;
hold on; axis off

% Proxies for marker shapes (spacing)
for ww = 1:numel(wavelengths)
    scatter(axLeg, nan, nan, marker_size, wave_shapes{ww}, 'k', 'filled', ...
        'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(ww)));
end

% Separator
plot(axLeg, nan, nan, 'w', 'DisplayName', ' ');

% Proxies for alpha (steepness)
for stt = 1:numel(wave_steepnesses)
    scatter(axLeg, nan, nan, marker_size, 'o', 'k', 'filled', ...
        'MarkerFaceAlpha', steepness_alpha(stt), ...
        'DisplayName', sprintf('$ak = %1.2f$', wave_steepnesses(stt)));
end

legend('Interpreter', 'latex', 'Box', 'off', 'FontSize', 10, 'Location', 'west');
hold off

% Plot axes labels
xlabel(t, '$\lambda / D$', 'Interpreter','latex')
linkaxes(h, 'xy')

clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing c axLeg ww stt
clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases
clear ww 


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOTTING: NORMALIZED STD AGAINST HARMONIC RATIO
% LOOPED OVER ALL CENTER TURBINES
% CONSIDERING A SINGLE DOF
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Which DOF to plot
DOF = 'z_kal';
name = DOF_names.(DOF);
symb = DOF_symbs.(DOF);
norm_symb = getDOFnormalization(DOF);

% Plotting
clc; close all
figure('color','white')
t = tiledlayout(1,length(centers) + 1);
sgtitle(sprintf('%s Floating Wind Farm %s ($%s$) Normalized STD: $\\sigma_{%s} / %s$', farm_arrangement, name, DOF_symbs.(DOF), symb, norm_symb), 'interpreter', 'latex', 'fontsize', 14)

% Loop through center turbines
for c = 1:length(centers)
    
    % Get turbine
    turbine = centers(c);
    colors = row_colors.(sprintf('Row%1.0f', c));
    
    % Plotting
    h(c) = nexttile;
    title(sprintf('Row %1.0f', c))
    hold on 

    % Loop through farm spacings
    for s = 1:length(farm_spacings)
        farm_spacing = ['SX', num2str(farm_spacings(s) * 10)];
        available_wave_cases = fieldnames(tracking.(farm_spacing));

        % Loop through wave steepnesses
        for st = 1:length(wave_steepnesses)
            wave_steepness = wave_steepnesses(st);
            steep = compose('%02d', round(100 * wave_steepness));
        
            % Loop through wavelengths
            for w = 1:length(wavelengths)
                wave = ['LM', num2str(wavelengths(w)), '_AK', steep{1}];
                harmonic_ratio = farm_spacings(s) / wavelengths(w);

                % Check that wave case is available in tracking data
                if ismember(wave, available_wave_cases)

                    % Normalizations
                    if ismember(DOF, translations)
                        amplitude = (wave_steepness * wavelengths(w) * 0.15) / (2 * pi);
                        normalization = amplitude;
            
                    elseif ismember(DOF, rotations)
                        normalization = wave_steepness;
                    end
    
                    % Convert rotations into rad
                    if ismember(DOF, rotations)
                        scatter(harmonic_ratio, deg2rad(deviations.(farm_spacing).(wave)(turbine).(DOF)) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');
    
                    % Leave translations as is
                    else
                        scatter(harmonic_ratio, deviations.(farm_spacing).(wave)(turbine).(DOF) / normalization, marker_size, 'filled', ...
                                'Marker', wave_shapes{w}, ...
                                'MarkerFaceColor', colors(s,:), ...
                                'MarkerFaceAlpha', steepness_alpha(st), ...
                                'HandleVisibility','off');
                    end
                end
            end
        end
    end

    % Legend for each plot showing colors
    for ss = 1:length(farm_spacings)
        plot(nan, nan, 'Color', colors(ss,:), 'linewidth', 3, ...
            'Displayname', sprintf('$S_x = %1.1fD', farm_spacings(ss)), 'HandleVisibility', 'on')
    end
    legend('Interpreter', 'latex', 'box', 'off', 'location', 'northeast', 'fontsize', 8)
    hold off
    xlim([0.5, 2.6])
end

% Generate outside legend for marker shape and transparency
axLeg = nexttile;
hold on; axis off

% Proxies for marker shapes (spacing)
for ww = 1:numel(wavelengths)
    scatter(axLeg, nan, nan, marker_size, wave_shapes{ww}, 'k', 'filled', ...
        'DisplayName', sprintf('$\\lambda = %1.0fD$', wavelengths(ww)));
end

% Separator
plot(axLeg, nan, nan, 'w', 'DisplayName', ' ');

% Proxies for alpha (steepness)
for stt = 1:numel(wave_steepnesses)
    scatter(axLeg, nan, nan, marker_size, 'o', 'k', 'filled', ...
        'MarkerFaceAlpha', steepness_alpha(stt), ...
        'DisplayName', sprintf('$ak = %1.2f$', wave_steepnesses(stt)));
end

legend('Interpreter', 'latex', 'Box', 'off', 'FontSize', 10, 'Location', 'west');
hold off

% Plot axes labels
xlabel(t, '$S_x / \lambda$', 'Interpreter','latex')
linkaxes(h, 'xy')

% ylim([0, 2])

clear d DOF name symb norm_symb h st wave_steepness steep s caze farm_spacing c axLeg ww stt
clear w wave harmonic_ratio amplitude normalization leg row turbine t available_wave_cases
clear ww 


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function row = turbineRow(turbineID, layout)
    % turbineRow: Figures out which row a turbine is in for both inline and
    % staggered configurations

    switch layout
        case 'Inline'
            row = ceil(turbineID / 3);
        case 'Staggered'
            rowSizes = [3 2 3 2];
            rowEdges = [0 cumsum(rowSizes)];
            row = find(turbineID > rowEdges(1:end-1) & ...
                       turbineID <= rowEdges(2:end));
        otherwise
            error('Unknown layout type')
    end
end


function output = getwaveproperties(wave)
    % getwaveproperties: Reads wave case name and returns wavelength,
    % steepness, and forcing frequency

    % Split wave name at underscore
    tmp = split(wave, '_');
    wavelength_string = tmp{1};
    steepness_string = tmp{2};

    % Get wavelengths and steepness from strings
    wavelength = wavelength_from_string.(wavelength_string);
    steepness = steepness_from_string.(steepness_string);

    % Get wave amplitude from steepness and wavelength
    amplitude = (steepness * wavelength * 0.15) / (2 * pi);

    % Returned values
    output.wavelength = wavelength;
    output.steepness = steepness;
    output.frequency = forcing_frequencies.(wavelength);
    output.amplitude = amplitude;
end



function unit = getDOFunits(DOF)
    % getDOFunits: scans input DOF string and outputs the corresponding
    % units

    % Get proper units
    if ismember(DOF, {'pitch_kal', 'roll_kal', 'yaw_kal'})
        unit = '[Deg]';
    elseif ismember(DOF, {'x_kal', 'y_kal', 'x_kal'})
        unit = '[m]';
    end
end



function norm_symb = getDOFnormalization(DOF)
    % getDOFnormalization: scans input DOF string and outputs the
    % corresponding normalizatio unit

    if ismember(DOF, {'x_kal', 'y_kal', 'z_kal'})
        norm_symb = 'a';
    elseif ismember(DOF, {'pitch_kal', 'roll_kal', 'yaw_kal'})
        norm_symb = 'ak';
    end
end





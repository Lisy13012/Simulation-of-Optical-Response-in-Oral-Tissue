%% 5-layer MC model (no blood vessels) - ONE graph per measure (improved plotting)

clear; close all;

%% === Settings ===
output_folder = 'Simulation_Results';
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end
fprintf('Figures will be saved in: %s\n', output_folder);

wavelengths = [415, 450]; % nm
simulation_time = 1; % minutes
conditions = {'keratinized','non-keratinized'};

%% Preallocate
reflectance = zeros(2, 2);
absorbance  = zeros(2, 2);
depth_profiles = cell(2, 2);
z_axis = [];

%% === Monte Carlo simulations ===
for iw = 1:2
    wl = wavelengths(iw);
    fprintf('\n=== Wavelength %d nm ===\n', wl);
    for ic = 1:2
        cond = conditions{ic};
        fprintf("  Condition: %s\n", cond);

        MCmatlab.closeMCmatlabFigures();
        model = MCmatlab.model;

        model.G.nx = 100; model.G.ny = 100; model.G.nz = 200;
        model.G.Lx = 0.1; model.G.Ly = 0.1; model.G.Lz = 0.1;

        global current_wavelength superficial_keratinized;
        current_wavelength = wl;
        superficial_keratinized = strcmp(cond,'keratinized');

        model.G.mediaPropertiesFunc = @mediaPropertiesFunc;
        model.G.geomFunc = @geometryDefinition_no_vessel;

        model.MC.useAllCPUs = true;
        model.MC.simulationTimeRequested = simulation_time;
        model.MC.matchedInterfaces = true;
        model.MC.boundaryType = 1;
        model.MC.wavelength = wl;
        model.MC.lightSource.sourceType = 2;

        model = runMonteCarlo(model);

        R = sum(model.MC.normalizedIrradiance_zneg(:))*model.G.dx*model.G.dy;
        reflectance(iw, ic) = R;
        absorbance(iw, ic) = -log10(max(R, eps));

        depth_profiles{iw,ic} = squeeze(mean(mean(model.MC.normalizedFluenceRate,1),2));

        if isempty(z_axis)
            z_axis = linspace(0, model.G.Lz, model.G.nz)*10;
        end

        fprintf('    -> Reflectance = %.5f ; Absorbance = %.5f\n', R, absorbance(iw, ic));
    end
end


%% ============================================================
%% === 1) FLUENCE PLOT WITH SHADED LAYERS AND LABELS ==========
%% ============================================================

figure; hold on;

layer_boundaries_mm = [0, 0.08, 0.16, 0.28, 0.405, 1.0];
layer_names = {'Superficial epithelium','Intermediate epithelium', ...
               'Basal epithelium','Superficial stroma','Deep stroma'};

pastel = [ ...
    1.00 0.80 0.85;
    0.90 0.80 1.00;
    0.80 0.90 1.00;
    0.80 1.00 0.90;
    0.95 1.00 0.90];

dark = [ ...
    0.80 0.20 0.30;
    0.50 0.20 0.70;
    0.20 0.40 0.70;
    0.20 0.70 0.40;
    0.60 0.70 0.20];

% Determine min/max fluence for shading
allf = [];
for iw = 1:2, for ic = 1:2, allf=[allf; depth_profiles{iw,ic}(:)]; end, end
ymin = min(allf);
ymax = max(allf);

% --- Background shading ---
for i = 1:5
    x1 = layer_boundaries_mm(i);
    x2 = layer_boundaries_mm(i+1);

    patch([x1 x2 x2 x1], [ymin ymin ymax ymax], pastel(i,:), ...
    'EdgeColor','none','FaceAlpha',0.35, ...
    'HandleVisibility','off');   

    % Text positioning (raised by 5% of height)
    text_x = mean([x1 x2]);
    if i < 5
        text_y = ymin + 0.10*(ymax-ymin);
        valign = 'bottom';
    else
        text_y = ymax - 0.10*(ymax-ymin);
        valign = 'top';
    end

    text(text_x, text_y, layer_names{i}, ...
        'Rotation', 90, ...
        'FontSize', 12, 'FontWeight','bold', ...
        'Color', dark(i,:), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment', valign);
end

% --- Correct curve styles ---
% Colors
blue = [0 0.2 1];
red  = [1 0 0];

% Correct styling:
% 415 K  -> blue solid
% 415 NK -> blue dashed
% 450 K  -> red solid
% 450 NK -> red dashed

curve_col   = {blue, blue, red, red};
curve_style = {'-', '--', '-', '--'};
labels      = {'415 K', ...
               '415 NK', ...
               '450 K', ...
               '450 NK'};

% --- Plot curves ---
idx = 1;
for iw = 1:2      % 415 / 450
    for ic = 1:2  % K / NK
        plot(z_axis, depth_profiles{iw,ic}, ...
            'Color', curve_col{idx}, ...
            'LineStyle', curve_style{idx}, ...
            'LineWidth', 2.2);
        idx = idx + 1;
    end
end

xlabel('Depth (mm)');
ylabel('Fluence (a.u.)');
title('Fluence vs Depth');
legend(labels, 'Location','northeast');
grid on; box on;


%% ============================================================
%% === 2) REFLECTANCE — POINTS ONLY, WITH UNITS ================
%% ============================================================

figR = figure('Name','Reflectance','Position',[200 200 700 450]); hold on;

Rvals = [reflectance(1,1), reflectance(1,2), reflectance(2,1), reflectance(2,2)];
xpos = 1:4;

point_colors = {blue, blue, red, red};
markers = {'o','d','o','d'};

for k = 1:4
    plot(xpos(k), Rvals(k), markers{k}, ...
        'MarkerSize', 10, ...
        'MarkerFaceColor', point_colors{k}, ...
        'MarkerEdgeColor', 'k', ...
        'LineStyle','none');
end

set(gca,'XTick',xpos,'XTickLabel',labels,'XTickLabelRotation',15);
ylabel('Reflectance (a.u.)');
title('Reflectance — 415/450 nm — Keratinized / Non-keratinized')
grid on; box on;

for k = 1:4
    text(xpos(k), Rvals(k)*1.04, sprintf('%.4f',Rvals(k)), ...
        'HorizontalAlignment','center', 'FontWeight','bold');
end


%% ============================================================
%% === 3) ABSORBANCE — POINTS ONLY, WITH UNITS =================
%% ============================================================

figA = figure('Name','Absorbance','Position',[200 200 700 450]); hold on;

Avals = [absorbance(1,1), absorbance(1,2), absorbance(2,1), absorbance(2,2)];

for k = 1:4
    plot(xpos(k), Avals(k), markers{k}, ...
        'MarkerSize', 10, ...
        'MarkerFaceColor', point_colors{k}, ...
        'MarkerEdgeColor','k', ...
        'LineStyle','none');
end

set(gca,'XTick',xpos,'XTickLabel',labels,'XTickLabelRotation',15);
ylabel('Absorbance (a.u.)');
title('Absorbance — 415/450 nm — Keratinized / Non-keratinized');
grid on; box on;

for k = 1:4
    text(xpos(k), Avals(k)*1.04, sprintf('%.4f',Avals(k)), ...
        'HorizontalAlignment','center', 'FontWeight','bold');
end


%% =================================================================
%% === GEOMETRY AND MEDIA PROPERTIES FUNCTIONS =====================
%% =================================================================

function M = geometryDefinition_no_vessel(X, ~, Z, ~)
    z0 = 0;
    t1 = 80e-4;
    t2 = 80e-4;
    t3 = 120e-4;
    t4 = 125e-4;

    M = ones(size(X));
    M(Z > z0) = 2;
    M(Z > z0+t1) = 3;
    M(Z > z0+t1+t2) = 4;
    M(Z > z0+t1+t2+t3) = 5;
    M(Z > z0+t1+t2+t3+t4) = 6;
end


function mediaProperties = mediaPropertiesFunc(~)
    global current_wavelength superficial_keratinized;
    mediaProperties = MCmatlab.mediumProperties;

    switch current_wavelength
        case 415
            mua = [3.0,3.0,3.0,6.22,6.22];
            mus_super = superficial_keratinized *170 + ~superficial_keratinized *55;
            mus = [mus_super,55,55,267,267];

        case 450
            mua = [2.1,2.1,2.1,3.11,3.11];
            mus_super = superficial_keratinized *140 + ~superficial_keratinized *40;
            mus = [mus_super,40,40,248.5,248.5];
    end

    g = [0.95,0.95,0.95,0.88,0.88];
    names = {'Superficial epithelium','Intermediate epithelium','Basal epithelium',...
             'Superficial stroma','Deep stroma'};

    for i = 1:5
        mediaProperties(i+1).name = names{i};
        mediaProperties(i+1).mua = mua(i);
        mediaProperties(i+1).mus = mus(i);
        mediaProperties(i+1).g = g(i);
    end
end

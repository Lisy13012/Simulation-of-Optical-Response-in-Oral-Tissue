%% MonteCarlo - Effect of small vessel depth (uniform distribution)
% 4 cases: 415nm K / 415nm NK / 450nm K / 450nm NK
% Multiple small cylinders (vessels) in the same horizontal plane,
% depth varying according to vessel_depths.
clear; close all; clc;

%% === Output folder
output_folder = 'Simulation_Results';
if ~exist(output_folder,'dir'), mkdir(output_folder); end
fprintf('Figures will be saved in: %s\n', output_folder);

%% === Simulation parameters
wavelengths = [415, 450]; % nm
vessel_depths = [200,300,400,500,600,700,800,900]*1e-4; % cm (200..900 µm)
simulation_time = 1; % minutes

%% Preallocation of results
nDepth = length(vessel_depths);
nWl   = length(wavelengths);

% Dimensions: depth x wavelength x ker (1=K,2=NK)
reflectance_avec     = zeros(nDepth, nWl, 2);
absorbance_avec      = zeros(nDepth, nWl, 2);
depth_profiles_avec  = cell(nDepth, nWl, 2);

reflectance_sans     = zeros(nWl, 2); % controls for K/NK
absorbance_sans      = zeros(nWl, 2);
depth_profiles_sans  = cell(nWl, 2);

%% ======================
%% STEP 1: CONTROLS (WITHOUT VESSELS)
%% ======================
for kstate = 1:2                 % 1 = keratinized, 2 = non-keratinized
    superficial_keratinized = (kstate==1);
    for iw = 1:nWl
        wl = wavelengths(iw);
        fprintf('\nControl: %d nm ; keratinized = %d\n', wl, superficial_keratinized);

        % Close previous MCmatlab figures (safe if function exists)
        try
            MCmatlab.closeMCmatlabFigures();
        catch
            % ignore
        end

        % Instantiate model
        model = MCmatlab.model;

        % Grid / domain
        model.G.nx = 100; model.G.ny = 100; model.G.nz = 200;
        model.G.Lx = 0.1; model.G.Ly = 0.1; model.G.Lz = 0.1; % cm

        % Globals for geometry / media
        global current_wavelength superficial_keratinized_global use_vessel current_vessel_depth;
        current_wavelength = wl;
        superficial_keratinized_global = superficial_keratinized;
        use_vessel = false;
        current_vessel_depth = vessel_depths(round(end/2)); % default (middle)

        model.G.mediaPropertiesFunc = @mediaPropertiesFunc_local;
        model.G.geomFunc = @geometryDefinition_small_vessels;

        % Plot and save geometry
        try
            fig_geom = figure('Visible','off');
            model = plot(model, 'G');
            ker_label = sprintf('K%d', double(superficial_keratinized));
            geom_name = fullfile(output_folder, sprintf('Geometry_Control_%dnm_%s.png', wl, ker_label));
            saveas(gcf, geom_name);
            close(gcf);
        catch ME
            warning('Could not save geometry for Control %d nm K=%d: %s', wl, superficial_keratinized, ME.message);
            try close(gcf); end
        end

        % MC parameters
        model.MC.useAllCPUs = true;
        model.MC.simulationTimeRequested = simulation_time;
        model.MC.matchedInterfaces = true;
        model.MC.boundaryType = 1;
        model.MC.wavelength = wl;
        model.MC.lightSource.sourceType = 2;

        % Run MC
        try
            model = runMonteCarlo(model);
        catch ME
            warning('runMonteCarlo failed for Control %d nm K=%d: %s', wl, superficial_keratinized, ME.message);
            continue;
        end

        % Store reflectance
        try
            R = sum(model.MC.normalizedIrradiance_zneg(:)) * model.G.dx * model.G.dy;
        catch
            R = NaN;
        end
        reflectance_sans(iw,kstate) = R;
        absorbance_sans(iw,kstate)  = -log10(max(R, eps));

        % Store depth profile
        try
            dp = squeeze(mean(mean(model.MC.normalizedFluenceRate,1),2));
            if isempty(dp), dp = []; end
        catch
            dp = [];
        end
        depth_profiles_sans{iw,kstate} = dp;

        fprintf(' Control -> R=%.5f , A=%.5f\n', reflectance_sans(iw,kstate), absorbance_sans(iw,kstate));
    end
end

%% ======================
%% STEP 2: WITH VESSELS
%% ======================
for kstate = 1:2
    superficial_keratinized = (kstate==1);
    for iw = 1:nWl
        wl = wavelengths(iw);

        for id = 1:nDepth
            current_vessel_depth = vessel_depths(id);

            fprintf('\nCase vessel_depth = %.4f cm / %d nm / ker=%d\n', ...
                current_vessel_depth, wl, superficial_keratinized);

            try
                MCmatlab.closeMCmatlabFigures();
            catch
            end

            % Model
            model = MCmatlab.model;
            model.G.nx = 100; model.G.ny = 100; model.G.nz = 200;
            model.G.Lx = 0.1; model.G.Ly = 0.1; model.G.Lz = 0.1;

            global current_wavelength superficial_keratinized_global use_vessel;
            current_wavelength = wl;
            superficial_keratinized_global = superficial_keratinized;
            use_vessel = true;

            model.G.mediaPropertiesFunc = @mediaPropertiesFunc_local;
            model.G.geomFunc = @geometryDefinition_small_vessels;

            % Save geometry figure
            try
                fig_geom = figure('Visible','off');
                model = plot(model,'G');
                ker_label = sprintf('K%d', double(superficial_keratinized));
                geom_name = fullfile(output_folder, ...
                    sprintf('Geometry_Vessels_z%.3f_%dnm_%s.png', ...
                    current_vessel_depth, wl, ker_label));
                saveas(gcf, geom_name);
                close(gcf);
            catch ME
                warning('Could not save geometry (vessels z=%.4f): %s', ...
                    current_vessel_depth, ME.message);
                try close(gcf); end
            end

            % MC setup
            model.MC.useAllCPUs = true;
            model.MC.simulationTimeRequested = simulation_time;
            model.MC.matchedInterfaces = true;
            model.MC.boundaryType = 1;
            model.MC.wavelength = wl;
            model.MC.lightSource.sourceType = 2;

            % Run MC
            try
                model = runMonteCarlo(model);
            catch ME
                warning('runMonteCarlo failed (vessels z=%.4f): %s', ...
                    current_vessel_depth, ME.message);
                continue;
            end

            % Reflectance
            try
                R = sum(model.MC.normalizedIrradiance_zneg(:)) * model.G.dx * model.G.dy;
            catch
                R = NaN;
            end
            reflectance_avec(id,iw,kstate) = R;
            absorbance_avec(id,iw,kstate)  = -log10(max(R, eps));

            % Depth profile
            try
                dp = squeeze(mean(mean(model.MC.normalizedFluenceRate,1),2));
                if isempty(dp), dp = []; end
            catch
                dp = [];
            end
            depth_profiles_avec{id,iw,kstate} = dp;

            fprintf('  -> R=%.5f , A=%.5f\n', ...
                reflectance_avec(id,iw,kstate), absorbance_avec(id,iw,kstate));
        end
    end
end

%% ======================
%% PLOTS
%% ======================
for kstate = 1:2
    ker_label = sprintf('K%d', double(kstate==1));
    for iw = 1:nWl
        wl = wavelengths(iw);

        figure;
        plot(vessel_depths*1e4, absorbance_avec(:,iw,kstate), 'LineWidth', 2);
        hold on;
        yline(absorbance_sans(iw,kstate), '--', 'LineWidth', 2);
        xlabel('Vessel depth (\mum)');
        ylabel('Absorbance (A = -log_{10}(R))');
        title(sprintf('Absorbance vs depth (%dnm %s)', wl, ker_label));
        legend('With vessels','Control');
        grid on;

        saveas(gcf, fullfile(output_folder, ...
            sprintf('Absorbance_vs_depth_%dnm_%s.png', wl, ker_label)));
    end
end

%% === LOCAL FUNCTIONS ======================================================

function M = geometryDefinition_small_vessels(X, Y, Z, ~)
    % Creates 5-layer structure + many horizontal x-oriented vessels
    global current_vessel_depth use_vessel;

    % Layers (cm)
    z0 = 0;
    t1 = 80e-4; t2 = 80e-4; t3 = 120e-4; t4 = 125e-4;

    M = ones(size(X));
    M(Z > z0) = 2;
    M(Z > z0+t1) = 3;
    M(Z > z0+t1+t2) = 4;
    M(Z > z0+t1+t2+t3) = 5;
    M(Z > z0+t1+t2+t3+t4) = 6;

    if ~use_vessel
        return;
    end

    % Vessel parameters
    vessel_radius = 5e-4;  % 50 µm

    % Estimate Z resolution
    if size(Z,3) >= 2
        dz = abs(Z(1,1,2) - Z(1,1,1));
    else
        dz = (max(Z(:)) - min(Z(:))) / 100;
    end
    vessel_half_thickness = max(dz, dz*1.5); % 1–2 voxels

    xmin = min(X(:)); xmax = max(X(:));
    ymin = min(Y(:)); ymax = max(Y(:));

    spacing = 3*vessel_radius;
    if spacing <= 0, spacing = vessel_radius*4; end

    xcenters = xmin + spacing/2 : spacing : xmax - spacing/2;
    ycenters = ymin + spacing/2 : spacing : ymax - spacing/2;

    vessel_z = current_vessel_depth;

    for xi = 1:length(xcenters)
        for yi = 1:length(ycenters)
            xc = xcenters(xi);
            yc = ycenters(yi);
            cond = ((X - xc).^2 + (Z - vessel_z).^2) <= vessel_radius^2;
            M(cond) = 7;
        end
    end
end

function mat = mediaPropertiesFunc_local(region)
    % Wavelength-dependent tissue optical properties
    global current_wavelength superficial_keratinized_global;

    wl = current_wavelength;
    isK = superficial_keratinized_global;

    % Dummy constants (use your real values)
    mu_s = 100; g = 0.9; mu_a = 1;

    mat.mua = mu_a * ones(size(region));
    mat.mus = mu_s * ones(size(region));
    mat.g   = g    * ones(size(region));
    mat.n   = 1.37 * ones(size(region));

    % Example: different properties for keratinized layer
    if isK
        mat.mua(region==1) = mat.mua(region==1) * 1.3;
        mat.mus(region==1) = mat.mus(region==1) * 1.1;
    end

    % Blood region (code 7)
    mat.mua(region==7) = 10 * mat.mua(region==7);
    mat.mus(region==7) = 0.5 * mat.mus(region==7);
end

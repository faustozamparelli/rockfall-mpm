%% MPM Material Point Generator - Square Gravity Test Case
% This script generates material points and boundary conditions for MPM simulations
% Simple rectangular domain with material interface
%
% QUICK START EXAMPLES:
%
% 1. Soft material above, rigid below (overburden on bedrock):
%    MATERIAL_CONFIG.pattern = 'soft_above_rigid';
%
% 2. Rigid material above, soft below (rigid layer on soft foundation):
%    MATERIAL_CONFIG.pattern = 'rigid_above_soft';
%
% 3. Adjust interface geometry:
%    MATERIAL_CONFIG.interface_slope = 0.3;   % Steeper interface
%    MATERIAL_CONFIG.interface_offset = 0.1;  % Higher starting point
%
clear all; close all; clc;

%% ========================================================================
%%                        USER CONFIGURATION
%% ========================================================================

%% 1. DOMAIN GEOMETRY AND MATERIAL PROPERTIES
% Define the physical domain and material properties
DOMAIN = struct();

% Physical domain bounding box (overall extent)
DOMAIN.size = 0.9;                    % Overall domain size [m]
DOMAIN.min_x = 0.3;                   % Left boundary [m]  
DOMAIN.max_x = 0.3 + DOMAIN.size;     % Right boundary [m]
DOMAIN.min_y = 0.001;                 % Bottom boundary [m]
DOMAIN.max_y = 0.001 + DOMAIN.size;   % Top boundary [m]

% MATERIAL CONFIGURATION - Easy to customize!
MATERIAL_CONFIG = struct();
MATERIAL_CONFIG.pattern = 'soft_above_rigid';     % Options: 'soft_above_rigid' or 'rigid_above_soft'
MATERIAL_CONFIG.interface_slope = 0.4;            % Slope of interface line (0 = horizontal)
MATERIAL_CONFIG.interface_offset = 0.1;           % Vertical position of interface [m from bottom]

% Material properties for different zones
MATERIAL = struct();
MATERIAL.rigid.E = 2e11;      % Young's modulus [Pa]
MATERIAL.rigid.nu = 0.3;      % Poisson's ratio [-]
MATERIAL.rigid.rho = 7800;    % Density [kg/m³]

MATERIAL.soft.E = 1e6;        % Young's modulus [Pa]
MATERIAL.soft.nu = 0.48;      % Poisson's ratio [-]
MATERIAL.soft.rho = 1100;     % Density [kg/m³]

%% 2. COMPUTATIONAL GRID SETUP
% Grid should extend beyond material domain to avoid boundary issues
GRID = struct();
GRID.min_x = 0.0;       % Grid left boundary [m]
GRID.max_x = 1.5;       % Grid right boundary [m] 
GRID.min_y = 0.0;       % Grid bottom boundary [m]
GRID.max_y = 1.5;       % Grid top boundary [m]
GRID.Nx = 10;           % Number of cells in x-direction
GRID.Ny = 10;           % Number of cells in y-direction

%% 3. MATERIAL DISCRETIZATION
% Control density of material points
DISCRETIZATION = struct();
DISCRETIZATION.material_cells_x = 12;   % Material subdivision in x
DISCRETIZATION.material_cells_y = 12;   % Material subdivision in y  
DISCRETIZATION.gauss_points = 2;       % Gauss points per cell (1, 2, 3, 4, or 5)

%% 4. LOADING CONDITIONS
LOADING = struct();
LOADING.gravity = -0*9.81;          % Gravitational acceleration [m/s²]
LOADING.traction_force = -1000;       % Applied traction force [N] on top surface

%% 5. BOUNDARY CONDITIONS
% Define which boundaries are constrained
BOUNDARY = struct();
BOUNDARY.fix_bottom_x = true;     % Fix bottom boundary in x-direction
BOUNDARY.fix_bottom_y = true;     % Fix bottom boundary in y-direction

%% ========================================================================
%%                     COMPUTATIONAL SECTION
%% ========================================================================

%% Calculate derived parameters
% Grid spacing
GRID.hx = (GRID.max_x - GRID.min_x) / GRID.Nx;
GRID.hy = (GRID.max_y - GRID.min_y) / GRID.Ny;

%% Generate material points using Gauss quadrature
fprintf('Generating material points...\n');
fprintf('Material domain: [%.3f, %.3f] x [%.3f, %.3f]\n', ...
        DOMAIN.min_x, DOMAIN.max_x, DOMAIN.min_y, DOMAIN.max_y);
fprintf('Discretization: %dx%d cells with %d Gauss points each\n', ...
        DISCRETIZATION.material_cells_x, DISCRETIZATION.material_cells_y, ...
        DISCRETIZATION.gauss_points^2);

% Get Gauss quadrature points and weights
[gauss_points_1d, gauss_weights_1d] = get_gauss_quadrature(DISCRETIZATION.gauss_points);

% Initialize arrays for material points
mat_points = [];
gauss_weights = [];

% Generate material points within the material domain
for i = 1:DISCRETIZATION.material_cells_x
    for j = 1:DISCRETIZATION.material_cells_y
        % Cell boundaries within material domain
        x_left = DOMAIN.min_x + (i-1) * (DOMAIN.max_x - DOMAIN.min_x) / DISCRETIZATION.material_cells_x;
        x_right = DOMAIN.min_x + i * (DOMAIN.max_x - DOMAIN.min_x) / DISCRETIZATION.material_cells_x;
        y_bottom = DOMAIN.min_y + (j-1) * (DOMAIN.max_y - DOMAIN.min_y) / DISCRETIZATION.material_cells_y;
        y_top = DOMAIN.min_y + j * (DOMAIN.max_y - DOMAIN.min_y) / DISCRETIZATION.material_cells_y;
        
        % Cell center and half-widths
        x_center = (x_left + x_right) / 2;
        y_center = (y_bottom + y_top) / 2;
        dx_half = (x_right - x_left) / 2;
        dy_half = (y_top - y_bottom) / 2;
        
        % Place Gauss points in this cell
        for ig = 1:DISCRETIZATION.gauss_points
            for jg = 1:DISCRETIZATION.gauss_points
                x_gauss = x_center + gauss_points_1d(ig) * dx_half;
                y_gauss = y_center + gauss_points_1d(jg) * dy_half;
                
                mat_points = [mat_points; x_gauss, y_gauss];
                
                % Gauss weight for this point (includes Jacobian transformation)
                jacobian = dx_half * dy_half;  % |J| = dx/2 * dy/2
                weight = jacobian * gauss_weights_1d(ig) * gauss_weights_1d(jg);
                gauss_weights = [gauss_weights; weight];
            end
        end
    end
end

NP = size(mat_points, 1);
fprintf('Generated %d material points\n', NP);

%% Create computational grid
x_g = GRID.min_x : GRID.hx : GRID.max_x;
y_g = GRID.min_y : GRID.hy : GRID.max_y;
[Xg, Yg] = meshgrid(x_g, y_g);

%% Assign material properties based on spatial distribution
fprintf('Assigning material properties...\n');
fprintf('Material pattern: %s\n', MATERIAL_CONFIG.pattern);

% Initialize material arrays
E = zeros(NP, 1);
nu = zeros(NP, 1);
rho = zeros(NP, 1);

% Define material interface based on configuration
interface_y = MATERIAL_CONFIG.interface_offset + MATERIAL_CONFIG.interface_slope * mat_points(:,1);

% Assign materials based on pattern
switch MATERIAL_CONFIG.pattern
    case 'soft_above_rigid'
        % Soft material above interface, rigid below
        is_soft = mat_points(:,2) > interface_y;
        is_rigid = ~is_soft;
        
    case 'rigid_above_soft'
        % Rigid material above interface, soft below
        is_rigid = mat_points(:,2) > interface_y;
        is_soft = ~is_rigid;
        
    otherwise
        error('Unknown material pattern: %s. Use ''soft_above_rigid'' or ''rigid_above_soft''', MATERIAL_CONFIG.pattern);
end

% Apply material properties
E(is_rigid) = MATERIAL.rigid.E;
nu(is_rigid) = MATERIAL.rigid.nu;
rho(is_rigid) = MATERIAL.rigid.rho;

E(is_soft) = MATERIAL.soft.E;
nu(is_soft) = MATERIAL.soft.nu;
rho(is_soft) = MATERIAL.soft.rho;

% Print material distribution statistics
fprintf('Material distribution:\n');
fprintf('  - Rigid particles: %d (%.1f%%)\n', sum(is_rigid), 100*sum(is_rigid)/NP);
fprintf('  - Soft particles: %d (%.1f%%)\n', sum(is_soft), 100*sum(is_soft)/NP);

%% Apply loading conditions

% Initialize force arrays
tp_x = zeros(NP, 1);  % Traction forces in x
tp_y = zeros(NP, 1);  % Traction forces in y
bp_x = zeros(NP, 1);  % Body forces in x (typically zero)
bp_y = LOADING.gravity * rho;  % Gravitational body forces

% Apply traction force to upper layer particles
is_upper_layer = (mat_points(:,2) == max(mat_points(:,2)));
if LOADING.traction_force ~= 0
    tp_y(is_upper_layer) = LOADING.traction_force;
    fprintf('Applied traction force %.2f N to %d particles on top surface\n', ...
            LOADING.traction_force, sum(is_upper_layer));
end

%% Initialize state variables
% Initialize stress and strain to zero
sigma = zeros(NP, 3);    % [sigma_xx, sigma_yy, sigma_xy]
epsilon = zeros(NP, 3);  % [eps_xx, eps_yy, gamma_xy]
%% ========================================================================
%%                        VISUALIZATION
%% ========================================================================

fprintf('Creating visualization...\n');

figure('Position', [100, 100, 1200, 500]);

% Plot 1: Material points colored by material type
subplot(1, 2, 1);

% Create material type indicator for visualization
material_type = ones(NP, 1);  % 1 = rigid (default)
material_type(is_soft) = 2;  % 2 = soft

% Color materials: rigid=blue, soft=red
colors = [0 0 1; 1 0 0];  % [blue; red]
scatter(mat_points(:,1), mat_points(:,2), 60, material_type, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
axis equal; 
title(sprintf('Material Distribution (%s)', MATERIAL_CONFIG.pattern));
xlabel('x [m]'); ylabel('y [m]');
colormap(gca, colors);
c = colorbar;
c.Ticks = [1.25, 1.75];
c.TickLabels = {'Rigid', 'Soft'};

% Set axis limits to focus on the material domain
xlim([DOMAIN.min_x - 0.1, DOMAIN.max_x + 0.1]);
ylim([DOMAIN.min_y - 0.1, DOMAIN.max_y + 0.1]);
grid on;

% Add material interface line
hold on;
x_interface = linspace(DOMAIN.min_x, DOMAIN.max_x, 100);
y_interface = MATERIAL_CONFIG.interface_offset + MATERIAL_CONFIG.interface_slope * x_interface;

% Only show interface where it's within the domain
valid_interface = y_interface >= DOMAIN.min_y & y_interface <= DOMAIN.max_y;
if any(valid_interface)
    plot(x_interface(valid_interface), y_interface(valid_interface), 'k--', 'LineWidth', 3);
end

% Plot 2: Applied forces
subplot(1, 2, 2);
scatter(mat_points(:,1), mat_points(:,2), 40, 'k', 'filled', 'MarkerFaceAlpha', 0.6);
hold on;

% Initialize legend entries
legend_entries = {'Material Points'};

% Show particles with applied traction forces
traction_particles = (tp_y ~= 0) | (tp_x ~= 0);
if any(traction_particles)
    scatter(mat_points(traction_particles,1), mat_points(traction_particles,2), ...
            80, 'r', 'filled', 'MarkerEdgeColor', 'k');
    legend_entries{end+1} = 'Traction Forces';
end

% Show boundary conditions
if BOUNDARY.fix_bottom_x || BOUNDARY.fix_bottom_y
    bottom_particles = mat_points(:,2) == min(mat_points(:,2));
    scatter(mat_points(bottom_particles,1), mat_points(bottom_particles,2), ...
            80, 'b', 's', 'filled', 'MarkerEdgeColor', 'k');
    legend_entries{end+1} = 'Fixed Boundaries';
end

axis equal; grid on;
xlim([DOMAIN.min_x - 0.1, DOMAIN.max_x + 0.1]);
ylim([DOMAIN.min_y - 0.1, DOMAIN.max_y + 0.1]);
title('Loading and Boundary Conditions');
xlabel('x [m]'); ylabel('y [m]');

% Only create legend if we have additional entries beyond material points
if length(legend_entries) > 1
    legend(legend_entries, 'Location', 'best');
end
hold off;

%% ========================================================================
%%                    BOUNDARY CONDITIONS SETUP
%% ========================================================================

fprintf('Setting up boundary conditions...\n');

% Create boundary condition vectors for grid nodes
% bc_x: 0 = free in x-direction, 1 = constrained in x-direction  
% bc_y: 0 = free in y-direction, 1 = constrained in y-direction
bc_x = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));
bc_y = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));

% Apply boundary conditions based on user settings
if BOUNDARY.fix_bottom_y
    % Fix bottom boundary in y-direction (y = GRID.min_y)
    bottom_nodes = (Yg(:) == GRID.min_y);
    bc_y(bottom_nodes) = int32(1);
    fprintf('Fixed %d nodes in y-direction (bottom boundary)\n', sum(bottom_nodes));
end

if BOUNDARY.fix_bottom_x
    % Fix bottom boundary in x-direction (y = GRID.min_y)  
    bottom_nodes = (Yg(:) == GRID.min_y);
    bc_x(bottom_nodes) = int32(1);
    fprintf('Fixed %d nodes in x-direction (bottom boundary)\n', sum(bottom_nodes));
end

%% ========================================================================
%%                        DATA STRUCTURE ASSEMBLY  
%% ========================================================================

fprintf('Assembling data structure...\n');

% Phase field parameters
PHASE_FIELD = struct();
PHASE_FIELD.length_scale = 1e-3;  
PHASE_FIELD.degradation = 0;      
PHASE_FIELD.energy_release = 1;   

DATA = struct(...
    "num_particles", NP, ...
    "x", mat_points(:,1), ...
    "y", mat_points(:,2), ...
    "dprops", struct(...
        "V_p", gauss_weights, ...
        "Young_p", E, ...
        "Poisson_p", nu, ...
        "b_x_p", bp_x, ...
        "b_y_p", bp_y, ...
        "t_x_p", tp_x, ...
        "t_y_p", tp_y, ...
        "f_ext_x_p", zeros(NP,1), ...
        "f_ext_y_p", zeros(NP,1), ...
        "ph_field_p", zeros(NP,1), ...
        "ell0_p", PHASE_FIELD.length_scale * ones(NP,1), ...
        "k_p", PHASE_FIELD.degradation * ones(NP,1), ...
        "Gc_p", PHASE_FIELD.energy_release * ones(NP,1), ...
        "H_p", zeros(NP,1), ...
        "phi_p", zeros(NP,1), ...
        "ux_p", zeros(NP,1), ...
        "uy_p", zeros(NP,1), ...
        "eps_xx_p", zeros(NP,1), ...
        "eps_yy_p", zeros(NP,1), ...
        "gamma_xy_p", zeros(NP,1), ...
        "sigma_xx_p", zeros(NP,1), ...
        "sigma_yy_p", zeros(NP,1), ...
        "sigma_xy_p", zeros(NP,1) ...
    ), ...
    "iprops", struct(...
        "labels", int64(0:NP-1)' ...
    ), ...
    "grid_properties", struct(...
        "nx", GRID.Nx, ...
        "ny", GRID.Ny, ...
        "hx", GRID.hx, ...
        "hy", GRID.hy ...
    ), ...
    "node_info", struct(...
        "bc_x", bc_x, ...
        "bc_y", bc_y ...
    ), ...
    "grid_vars", struct(...
        "x_g", Xg(:), ...
        "y_g", Yg(:), ...
        "ux", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "uy", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_x_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_y_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ph_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "phi_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1) ...
    ));

%% Export to JSON
fprintf('Exporting to DATA.json...\n');
json = jsonencode(DATA);
FID = fopen("DATA.json", "w");
fprintf(FID, json);
fclose(FID);

%% Summary
fprintf('\n');
fprintf('=== SIMULATION SETUP SUMMARY ===\n');
fprintf('Material domain: [%.3f, %.3f] x [%.3f, %.3f] m\n', ...
        DOMAIN.min_x, DOMAIN.max_x, DOMAIN.min_y, DOMAIN.max_y);
fprintf('Computational grid: %dx%d cells\n', GRID.Nx, GRID.Ny);
fprintf('Grid spacing: %.3f x %.3f m\n', GRID.hx, GRID.hy);
fprintf('Material points: %d total (%d rigid, %d soft)\n', ...
        NP, sum(is_rigid), sum(is_soft));
fprintf('Discretization: %dx%d cells with %d Gauss points each\n', ...
        DISCRETIZATION.material_cells_x, DISCRETIZATION.material_cells_y, ...
        DISCRETIZATION.gauss_points^2);
fprintf('Applied forces: gravity=%.1f m/s², traction=%.1f N\n', ...
        LOADING.gravity, LOADING.traction_force);
fprintf('Boundary conditions: bottom_x=%s, bottom_y=%s\n', ...
        logical2str(BOUNDARY.fix_bottom_x), logical2str(BOUNDARY.fix_bottom_y));
fprintf('Data exported successfully to DATA.json\n');
fprintf('==============================\n');

%% ========================================================================
%%                           HELPER FUNCTIONS
%% ========================================================================

%% Function to get Gauss quadrature points and weights
function [points, weights] = get_gauss_quadrature(ngauss)
    % Returns Gauss-Legendre quadrature points and weights for interval [-1,1]
    % 
    % Input:  ngauss - number of quadrature points (1-5 supported)
    % Output: points - quadrature points in [-1,1]
    %         weights - corresponding quadrature weights
    
    switch ngauss
        case 1
            % 1-point Gauss quadrature (midpoint rule)
            points = [0];
            weights = [2];
            
        case 2
            % 2-point Gauss quadrature
            points = [-1/sqrt(3), 1/sqrt(3)];
            weights = [1, 1];
            
        case 3
            % 3-point Gauss quadrature
            points = [-sqrt(3/5), 0, sqrt(3/5)];
            weights = [5/9, 8/9, 5/9];
            
        case 4
            % 4-point Gauss quadrature
            a = sqrt(3/7 - 2/7*sqrt(6/5));
            b = sqrt(3/7 + 2/7*sqrt(6/5));
            w1 = (18 + sqrt(30))/36;
            w2 = (18 - sqrt(30))/36;
            points = [-b, -a, a, b];
            weights = [w2, w1, w1, w2];
            
        case 5
            % 5-point Gauss quadrature
            a = 1/3 * sqrt(5 - 2*sqrt(10/7));
            b = 1/3 * sqrt(5 + 2*sqrt(10/7));
            w1 = (322 + 13*sqrt(70))/900;
            w2 = (322 - 13*sqrt(70))/900;
            points = [-b, -a, 0, a, b];
            weights = [w2, w1, 128/225, w1, w2];
            
        otherwise
            error('ngauss = %d not implemented. Supported values: 1, 2, 3, 4, 5', ngauss);
    end
end

%% Helper function for logical to string conversion
function str = logical2str(val)
    if val
        str = 'true';
    else
        str = 'false';
    end
end
                    

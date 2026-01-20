%% MPM Towers Point Generator - Compact Version
% Generates material points and boundary conditions for twin towers fracture simulation
clear; clc;

%% =============================================================================
%%                              CONFIGURATION
%% =============================================================================

% Domain geometry
DOMAIN = struct(...
    'size', 0.9, 'min_x', 0.3, 'min_y', 0.001, ...              % Overall domain
    'clay_height', 0.6, 'tower_width', 0.4, 'tower_height', 1); % towers geometry
DOMAIN.max_x = DOMAIN.min_x + DOMAIN.size;
DOMAIN.max_y = DOMAIN.min_y + DOMAIN.clay_height + DOMAIN.tower_height;

% Material properties
MATERIAL = struct(...
    'rigid', struct('E', 29.4e9, 'nu', 0.3, 'rho', 7800), ...   % Rigid material (conglomerate-like)
    'soft', struct('E', 0.8e9, 'nu', 0.48, 'rho', 1100));       % Soft material (clay-like)

% Material interface configuration - Two lines defining soft zone (sandwich structure)
INTERFACE = struct(...
    'pattern', 'sandwich', ...                      % Pattern: rigid_below-soft-rigid_above
    'lower_slope', 0.4, 'lower_offset', 0.07, ...   % Lower boundary of soft zone: y = lower_offset + lower_slope * x
    'upper_slope', 0.19, 'upper_offset', 0.3);     % Upper boundary of soft zone: y = upper_offset + upper_slope * x

% Discretization parameters
target_cell_size = 0.075;  % Target square cell size [m]
gauss_points = 2;          % Gauss points per cell (1, 2, 3, 4, or 5)

% Loading conditions
LOADING = struct('gravity', -9.81, 'traction_force', 0, 'gap_compression', 0);

% Boundary conditions (easy to customize)
BOUNDARY = struct(...
    'fix_bottom_x', true, 'fix_bottom_y', true, ...              % Bottom boundary
    'fix_right_x', true, 'fix_right_y', true);                   % Right boundary

% Phase field parameters (for fracture mechanics)
PHASE_FIELD = struct('length_scale', 1e-3, 'degradation', 0, 'energy_release', 1);

% Cave/hole configuration (optional material removal)
CAVE = struct(...
    'enabled', true, ...                    % Set to false to disable cave
    'center_x', 0.3, ...                   % X-coordinate of cave center
    'center_y', 0.35, ...                    % Y-coordinate of cave center
    'radius', 0.1);                             % Radius of circular cave

%% =============================================================================
%%                           COMPUTATION
%% =============================================================================

% Calculate discretization
domain_width = DOMAIN.max_x - DOMAIN.min_x;
domain_height = DOMAIN.max_y - DOMAIN.min_y;
cells_x = round(domain_width / target_cell_size);
cells_y = round(domain_height / target_cell_size);
hx = domain_width / cells_x;
hy = domain_height / cells_y;

fprintf('Discretization: %dx%d cells, cell size: %.3fx%.3f m\n', cells_x, cells_y, hx, hy);

% Setup computational grid (with buffer zones)
buffer_cells = max(2, ceil(DOMAIN.min_x / hx));  % Symmetric buffer
GRID = struct(...
    'min_x', 0, 'min_y', 0, ...
    'max_x', DOMAIN.max_x + buffer_cells * hx, ...
    'max_y', DOMAIN.max_y + 3 * hy, ...
    'hx', hx, 'hy', hy);
GRID.Nx = round((GRID.max_x - GRID.min_x) / GRID.hx);
GRID.Ny = round((GRID.max_y - GRID.min_y) / GRID.hy);

% Generate material points using Gauss quadrature
[gauss_1d, weights_1d] = get_gauss_quadrature(gauss_points);
mat_points = []; gauss_weights = [];

for i = 1:cells_x
    for j = 1:cells_y
        % Cell boundaries
        x_left = DOMAIN.min_x + (i-1) * hx;
        x_right = x_left + hx;
        y_bottom = DOMAIN.min_y + (j-1) * hy;
        y_top = y_bottom + hy;
        
        % Cell center
        x_center = (x_left + x_right) / 2;
        y_center = (y_bottom + y_top) / 2;
        
        % Place Gauss points in cell
        for ig = 1:gauss_points
            for jg = 1:gauss_points
                x = x_center + gauss_1d(ig) * hx/2;
                y = y_center + gauss_1d(jg) * hy/2;
                
                if is_in_twin_towers(x, y, DOMAIN)
                    mat_points = [mat_points; x, y];
                    jacobian = hx * hy / 4;  % |J| = dx/2 * dy/2
                    gauss_weights = [gauss_weights; jacobian * weights_1d(ig) * weights_1d(jg)];
                end
            end
        end
    end
end

NP = size(mat_points, 1);
fprintf('Generated %d material points\n', NP);

% Remove material points in cave region (if enabled)
if CAVE.enabled
    % Calculate distance from cave center
    dx = mat_points(:,1) - CAVE.center_x;
    dy = mat_points(:,2) - CAVE.center_y;
    dist = sqrt(dx.^2 + dy.^2);
    
    % Remove all points within the circular cave region
    in_cave = (dist < CAVE.radius);
    
    % Remove points and their weights
    mat_points(in_cave, :) = [];
    gauss_weights(in_cave) = [];
    
    fprintf('Removed %d points in cave region\n', sum(in_cave));
    NP = size(mat_points, 1);
    fprintf('Remaining material points: %d\n', NP);
end

% Assign material properties based on sandwich structure
switch INTERFACE.pattern
    case 'sandwich'
        % Calculate both interface lines
        lower_interface_y = INTERFACE.lower_offset + INTERFACE.lower_slope * mat_points(:,1);
        upper_interface_y = INTERFACE.upper_offset + INTERFACE.upper_slope * mat_points(:,1);
        % Soft zone exists only where upper line is above lower line
        is_soft = (mat_points(:,2) > lower_interface_y) & (mat_points(:,2) < upper_interface_y) & (upper_interface_y > lower_interface_y);
        is_rigid = ~is_soft;
    case 'rigid_above_soft'
        interface_y = INTERFACE.offset + INTERFACE.slope * mat_points(:,1);
        is_rigid = mat_points(:,2) > interface_y;
        is_soft = ~is_rigid;
    case 'soft_above_rigid'
        interface_y = INTERFACE.offset + INTERFACE.slope * mat_points(:,1);
        is_rigid = mat_points(:,2) <= interface_y;
        is_soft = ~is_rigid;
end

% Material property arrays
E = zeros(NP,1); nu = zeros(NP,1); rho = zeros(NP,1);
E(is_rigid) = MATERIAL.rigid.E; nu(is_rigid) = MATERIAL.rigid.nu; rho(is_rigid) = MATERIAL.rigid.rho;
E(is_soft) = MATERIAL.soft.E; nu(is_soft) = MATERIAL.soft.nu; rho(is_soft) = MATERIAL.soft.rho;

fprintf('Material points: %d rigid (%.1f%%), %d soft (%.1f%%)\n', ...
        sum(is_rigid), 100*sum(is_rigid)/NP, sum(is_soft), 100*sum(is_soft)/NP);

% Apply loading conditions
tp_x = zeros(NP,1); tp_y = zeros(NP,1);           % Traction forces
bp_x = zeros(NP,1); bp_y = LOADING.gravity * rho; % Body forces
sigma_xx_p=zeros(NP,1);
sigma_yy_p=zeros(NP,1); %-rho.*abs(LOADING.gravity).*(DOMAIN.max_y-mat_points(:,2));

% Apply traction force to top surface
if LOADING.traction_force ~= 0
    is_top = (mat_points(:,2) == max(mat_points(:,2)));
    tp_y(is_top) = LOADING.traction_force;
    fprintf('Applied traction force %.1f N to %d top particles\n', LOADING.traction_force, sum(is_top));
end

% Apply gap compression forces (if specified)
if LOADING.gap_compression ~= 0
    [tp_x] = apply_gap_compression(mat_points, tp_x, DOMAIN, LOADING.gap_compression);
end

% Setup grid nodes and boundary conditions
x_g = GRID.min_x : GRID.hx : GRID.max_x;
y_g = GRID.min_y : GRID.hy : GRID.max_y;
[Xg, Yg] = meshgrid(x_g, y_g);

bc_x = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));
bc_y = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));

% Apply boundary conditions
if BOUNDARY.fix_bottom_x, bc_x(Yg(:) == GRID.min_y) = int32(1); end
if BOUNDARY.fix_bottom_y, bc_y(Yg(:) == GRID.min_y) = int32(1); end
if BOUNDARY.fix_right_x, bc_x(Xg(:) == DOMAIN.max_x) = int32(1); end
if BOUNDARY.fix_right_y, bc_y(Xg(:) == DOMAIN.max_x) = int32(1); end

fprintf('Applied boundary conditions: bottom_x=%s, bottom_y=%s, right_x=%s, right_y=%s\n', ...
        bool2str(BOUNDARY.fix_bottom_x), bool2str(BOUNDARY.fix_bottom_y), ...
        bool2str(BOUNDARY.fix_right_x), bool2str(BOUNDARY.fix_right_y));

%% =============================================================================
%%                            VISUALIZATION
%% =============================================================================

% Create visualization
figure('Position', [100, 100, 1000, 500]);

% Plot 1: Material distribution
subplot(1,2,1);
material_type = is_rigid + 1;  % 1=soft, 2=rigid
colors = [1 0 0; 0 0 1];  % red=soft, blue=rigid
scatter(mat_points(:,1), mat_points(:,2), 50, material_type, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
colormap(gca, colors); 
c = colorbar; c.Ticks = [1.25, 1.75]; c.TickLabels = {'Soft', 'Rigid'};
hold on;

% Add interface line(s) based on pattern
x_int = linspace(DOMAIN.min_x, DOMAIN.max_x, 100);
switch INTERFACE.pattern
    case 'sandwich'
        % Plot both interface lines
        y_lower = INTERFACE.lower_offset + INTERFACE.lower_slope * x_int;
        y_upper = INTERFACE.upper_offset + INTERFACE.upper_slope * x_int;
        plot(x_int, y_lower, 'k--', 'LineWidth', 2, 'DisplayName', 'Lower Interface');
        plot(x_int, y_upper, 'k--', 'LineWidth', 2, 'DisplayName', 'Upper Interface');
    otherwise
        % Plot single interface line (for backward compatibility)
        y_int = INTERFACE.offset + INTERFACE.slope * x_int;
        plot(x_int, y_int, 'k--', 'LineWidth', 2, 'DisplayName', 'Interface');
end

% Add tower boundary
tower_boundary_y = DOMAIN.min_y + DOMAIN.clay_height;
plot([DOMAIN.min_x, DOMAIN.max_x], [tower_boundary_y, tower_boundary_y], 'k:', 'LineWidth', 1);

% Add cave outline (if enabled)
if CAVE.enabled
    theta = linspace(0, 2*pi, 100);
    cave_x = CAVE.center_x + CAVE.radius * cos(theta);
    cave_y = CAVE.center_y + CAVE.radius * sin(theta);
    plot(cave_x, cave_y, 'm-', 'LineWidth', 2, 'DisplayName', 'Cave');
end

axis equal; grid on;
title(sprintf('Material Distribution (%s)', INTERFACE.pattern));
xlabel('x [m]'); ylabel('y [m]');

% Plot 2: Boundary conditions
subplot(1,2,2);
scatter(mat_points(:,1), mat_points(:,2), 30, 'k', 'filled', 'MarkerFaceAlpha', 0.6);
hold on;

legend_handles = []; legend_entries = {};

% Show boundary condition particles
tolerance_x = GRID.hx / 2; tolerance_y = GRID.hy / 2;

% Y-fixed particles
y_fixed = false(NP,1);
if BOUNDARY.fix_bottom_y
    y_fixed = y_fixed | (abs(mat_points(:,2) - min(mat_points(:,2))) < tolerance_y);
end
if BOUNDARY.fix_right_y
    y_fixed = y_fixed | (abs(mat_points(:,1) - max(mat_points(:,1))) < tolerance_x);
end
if any(y_fixed)
    h1 = scatter(mat_points(y_fixed,1), mat_points(y_fixed,2), 60, 'b', 'filled', 'MarkerEdgeColor', 'k');
    legend_handles(end+1) = h1; legend_entries{end+1} = 'Y-Fixed';
end

% X-fixed particles  
x_fixed = false(NP,1);
if BOUNDARY.fix_bottom_x
    x_fixed = x_fixed | (abs(mat_points(:,2) - min(mat_points(:,2))) < tolerance_y);
end
if BOUNDARY.fix_right_x
    x_fixed = x_fixed | (abs(mat_points(:,1) - max(mat_points(:,1))) < tolerance_x);
end
if any(x_fixed)
    h2 = scatter(mat_points(x_fixed,1), mat_points(x_fixed,2), 80, 'r', 'o', 'LineWidth', 2, 'MarkerFaceColor', 'none');
    legend_handles(end+1) = h2; legend_entries{end+1} = 'X-Fixed';
end

% Traction forces
traction_particles = (tp_x ~= 0) | (tp_y ~= 0);
if any(traction_particles)
    h3 = scatter(mat_points(traction_particles,1), mat_points(traction_particles,2), 60, 'g', 'filled', 'MarkerEdgeColor', 'k');
    legend_handles(end+1) = h3; legend_entries{end+1} = 'Traction Forces';
end

axis equal; grid on;
title('Boundary Conditions');
xlabel('x [m]'); ylabel('y [m]');
if ~isempty(legend_handles)
    legend(legend_handles, legend_entries, 'Location', 'best');
end

%% =============================================================================
%%                            DATA EXPORT
%% =============================================================================

% Assemble data structure for export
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
        "sigma_xx_p", sigma_xx_p, ...
        "sigma_yy_p", sigma_yy_p, ...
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
        "f_int_x_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_int_y_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ph_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "ph_field_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1) ...
    ));

% Export to JSON
json = jsonencode(DATA);
fid = fopen("DATA.json", "w");
fprintf(fid, json);
fclose(fid);

fprintf('\n=== EXPORT COMPLETE ===\n');
fprintf('Material points: %d\n', NP);
fprintf('Grid: %dx%d cells\n', GRID.Nx, GRID.Ny);
fprintf('Data exported to DATA.json\n');

%% =============================================================================
%%                           HELPER FUNCTIONS  
%% =============================================================================

function inside = is_in_twin_towers(x, y, DOMAIN)
    % Check if point (x,y) is inside twin towers geometry
    bulk_top = DOMAIN.min_y + DOMAIN.clay_height;
    
    % Check bulk (lower rectangular part)
    if y <= bulk_top
        inside = (x >= DOMAIN.min_x) && (x <= DOMAIN.max_x);
        return;
    end
    
    % Check towers (upper part)
    if y > bulk_top && y <= DOMAIN.max_y
        left_center = DOMAIN.min_x + DOMAIN.tower_width/2;
        right_center = DOMAIN.max_x - DOMAIN.tower_width/2;
        
        in_left_tower = abs(x - left_center) <= DOMAIN.tower_width/2;
        in_right_tower = abs(x - right_center) <= DOMAIN.tower_width/2;
        
        inside = in_left_tower || in_right_tower;
    else
        inside = false;
    end
end

function [points, weights] = get_gauss_quadrature(n)
    % Gauss-Legendre quadrature points and weights for [-1,1]
    switch n
        case 1
            points = 0; weights = 2;
        case 2  
            points = [-1 1]/sqrt(3); weights = [1 1];
        case 3
            points = [-sqrt(3/5) 0 sqrt(3/5)]; weights = [5/9 8/9 5/9];
        case 4
            a = sqrt(3/7 - 2/7*sqrt(6/5)); b = sqrt(3/7 + 2/7*sqrt(6/5));
            w1 = (18 + sqrt(30))/36; w2 = (18 - sqrt(30))/36;
            points = [-b -a a b]; weights = [w2 w1 w1 w2];
        case 5
            a = sqrt(5 - 2*sqrt(10/7))/3; b = sqrt(5 + 2*sqrt(10/7))/3;
            w1 = (322 + 13*sqrt(70))/900; w2 = (322 - 13*sqrt(70))/900;
            points = [-b -a 0 a b]; weights = [w2 w1 128/225 w1 w2];
        otherwise
            error('Gauss quadrature with %d points not implemented', n);
    end
end

function tp_x = apply_gap_compression(mat_points, tp_x, DOMAIN, compression)
    % Apply compression forces to gap walls between towers
    clay_top = DOMAIN.min_y + DOMAIN.clay_height;
    tower_top = DOMAIN.max_y;
    
    % Find particles in tower region
    in_towers = (mat_points(:,2) > clay_top) & (mat_points(:,2) <= tower_top);
    
    if ~any(in_towers), return; end
    
    % Tower boundaries
    left_center = DOMAIN.min_x + DOMAIN.tower_width/2;
    right_center = DOMAIN.max_x - DOMAIN.tower_width/2;
    
    % Left tower: find rightmost particles (facing gap)
    in_left = in_towers & (mat_points(:,1) <= left_center + DOMAIN.tower_width/2);
    if any(in_left)
        left_x_coords = unique(mat_points(in_left, 1));
        rightmost_x = max(left_x_coords);
        left_gap_wall = in_towers & (mat_points(:,1) == rightmost_x);
        tp_x(left_gap_wall) = compression;
        fprintf('Applied compression %.1f N to %d left tower particles\n', compression, sum(left_gap_wall));
    end
    
    % Right tower: find leftmost particles (facing gap)
    in_right = in_towers & (mat_points(:,1) >= right_center - DOMAIN.tower_width/2);
    if any(in_right)
        right_x_coords = unique(mat_points(in_right, 1));
        leftmost_x = min(right_x_coords);
        right_gap_wall = in_towers & (mat_points(:,1) == leftmost_x);
        tp_x(right_gap_wall) = -compression;
        fprintf('Applied compression %.1f N to %d right tower particles\n', compression, sum(right_gap_wall));
    end
end

function str = bool2str(val)
    if val, str = 'true'; else str = 'false'; end
end

                    

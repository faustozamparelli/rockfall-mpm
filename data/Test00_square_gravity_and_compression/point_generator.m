%% MPM Material Point Generator - Compact Version
% Generates material points and boundary conditions for square domain simulation
clear; clc;

%% =============================================================================
%%                              CONFIGURATION
%% =============================================================================

% Domain geometry
DOMAIN = struct('sizex', 260, 'sizey', 340, 'min_x', 100, 'min_y', 0);
DOMAIN.max_x = DOMAIN.min_x + DOMAIN.sizex;
DOMAIN.max_y = DOMAIN.min_y + DOMAIN.sizey;

% Material properties
MATERIAL = struct(...
    'rigid', struct('E', 29.4e9, 'nu', 0.27, 'rho', 2600), ...
    'soft', struct('E', 0.8e9, 'nu', 0.24, 'rho', 2300));

% Material interface configuration
INTERFACE = struct(...
    'pattern', 'sandwich', ...              % Options: 'soft_above_rigid', 'rigid_above_soft', 'sandwich'
    'slope', 0.4, 'offset', 0.1, ...               % Single interface: y = offset + slope * x
    'lower_slope', -0.4528, 'lower_offset', 185.283, ...   % Sandwich: lower boundary
    'upper_slope', -0.4528, 'upper_offset', 205.283);      % Sandwich: upper boundary

% Discretization parameters
target_cell_size = 2.5;  % Target square cell size [m]
gauss_points = 3;          % Gauss points per cell (1, 2, 3, 4, or 5)

% Loading conditions
LOADING = struct('gravity', -9.81, 'traction_force',0);

% Boundary conditions
BOUNDARY = struct('fix_bottom_x', true, 'fix_bottom_y', true,'fix_left_x',true,'fix_left_y',true);

% Weakly imposed boundary conditions
BOUNDARY_W = struct(...
    'enable_inner_walls', true, ...
    'fix_inner_walls_x', true, ...
    'fix_inner_walls_y', true, ...
    'value_left_inner_wall_x', -1e-5, ...
    'value_right_inner_wall_x', 1e-5, ...
    'value_inner_walls_y', 0.0, ...
    'penalty_parameter', 1e7);

% Cave/hole configuration (optional material removal)
CAVE = struct('enabled', true, 'center_x', 370, 'center_y', 100, 'radius', 25);

% Tower separation configuration (optional rigid part separation)
% The gap always starts from the top of the domain and extends downwards
TOWER_SEPARATION = struct(...
    'enabled', true, ...                     % Enable/disable tower separation
    'aperture_height', 180, ...               % How far down from top the gap extends [m]
    'aperture_width', 10, ...                % How deep the gap penetrates into tower [m]
    'x_front', 280);                         % X-position of front face of gap [m]

% Phase field parameters (for fracture mechanics)
PHASE_FIELD = struct('length_scale', 1, 'degradation', 0, 'energy_release', 1);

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
                
                mat_points = [mat_points; x, y];
                jacobian = hx * hy / 4;  % |J| = dx/2 * dy/2
                gauss_weights = [gauss_weights; jacobian * weights_1d(ig) * weights_1d(jg)];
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

% Remove material points in tower separation (if enabled)
if TOWER_SEPARATION.enabled
    % Gap starts from top of domain and extends downwards
    x_back = TOWER_SEPARATION.x_front - TOWER_SEPARATION.aperture_width;
    x_front = TOWER_SEPARATION.x_front;
    y_top = DOMAIN.max_y;
    y_bottom = DOMAIN.max_y - TOWER_SEPARATION.aperture_height;
    
    % Identify points in the vertical gap region
    % The gap extends from x_back to x_front (width/depth into tower)
    % and from y_bottom to y_top (height, starting from top going down)
    in_aperture_x = (mat_points(:,1) >= x_back) & (mat_points(:,1) <= x_front);
    in_aperture_y = (mat_points(:,2) >= y_bottom) & (mat_points(:,2) <= y_top);
    in_separation = in_aperture_x & in_aperture_y;
    
    % Remove points in the vertical gap
    mat_points(in_separation, :) = [];
    gauss_weights(in_separation) = [];
    
    fprintf('Tower separation: Removed %d points in vertical gap (from top at y=%.1f down to y=%.1f)\n', ...
            sum(in_separation), y_top, y_bottom);
    NP = size(mat_points, 1);
    fprintf('Remaining material points: %d\n', NP);
end

% Assign material properties based on interface pattern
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
        is_soft = mat_points(:,2) > interface_y;
        is_rigid = ~is_soft;
end
is_soft = ~is_rigid;

% Material property arrays
E = zeros(NP,1); nu = zeros(NP,1); rho = zeros(NP,1);
E(is_rigid) = MATERIAL.rigid.E; nu(is_rigid) = MATERIAL.rigid.nu; rho(is_rigid) = MATERIAL.rigid.rho;
E(is_soft) = MATERIAL.soft.E; nu(is_soft) = MATERIAL.soft.nu; rho(is_soft) = MATERIAL.soft.rho;

fprintf('Material points: %d rigid (%.1f%%), %d soft (%.1f%%)\n', ...
        sum(is_rigid), 100*sum(is_rigid)/NP, sum(is_soft), 100*sum(is_soft)/NP);

% Apply loading conditions
tp_x = zeros(NP,1); tp_y = zeros(NP,1);           % Traction forces
bp_x = zeros(NP,1); bp_y = LOADING.gravity * rho; % Body forces
sigma_xx_p = zeros(NP,1); sigma_yy_p = zeros(NP,1); sigma_xy_p = zeros(NP,1);
eps_xx_p = zeros(NP,1); eps_yy_p = zeros(NP,1); gamma_xy_p = zeros(NP,1);

% Apply traction force to top surface
if LOADING.traction_force ~= 0
    is_top = (mat_points(:,2) == max(mat_points(:,2)));
    tp_y(is_top) = LOADING.traction_force;
    fprintf('Applied traction force %.1f N to %d top particles\n', LOADING.traction_force, sum(is_top));
end

% Setup grid nodes and boundary conditions
x_g = GRID.min_x : GRID.hx : GRID.max_x;
y_g = GRID.min_y : GRID.hy : GRID.max_y;
[Xg, Yg] = meshgrid(x_g, y_g);

bc_x = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));
bc_y = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));

weak_bc_x = int64(zeros(NP,1));
weak_bc_y = int64(zeros(NP,1));
weak_bc_x_val = zeros(NP,2); % [prescribed value, penalty parameter]
weak_bc_y_val = zeros(NP,2); % [prescribed value, penalty parameter]

% Apply boundary conditions
if BOUNDARY.fix_bottom_x, bc_x(Yg(:) == GRID.min_y) = int32(1); end
if BOUNDARY.fix_bottom_y, bc_y(Yg(:) == GRID.min_y) = int32(1); end
if BOUNDARY.fix_left_x, bc_x(Xg(:) == 100) = int32(1); end
if BOUNDARY.fix_left_y, bc_y(Xg(:) == 100) = int32(1); end

% Apply weak boundary conditions on inner walls of the fracture gap
if TOWER_SEPARATION.enabled && BOUNDARY_W.enable_inner_walls
    x_back = TOWER_SEPARATION.x_front - TOWER_SEPARATION.aperture_width;
    x_front = TOWER_SEPARATION.x_front;
    y_top = DOMAIN.max_y;
    y_bottom = DOMAIN.max_y - TOWER_SEPARATION.aperture_height;

    tol = 1e-10;

    in_fracture_height = (mat_points(:,2) >= (y_bottom - tol)) & (mat_points(:,2) <= (y_top + tol));

    left_candidates = in_fracture_height & (mat_points(:,1) < x_back);
    right_candidates = in_fracture_height & (mat_points(:,1) > x_front);

    on_left_inner_wall = false(NP,1);
    if any(left_candidates)
        left_dist = x_back - mat_points(left_candidates,1);
        min_left_dist = min(left_dist);
        left_selector = left_candidates & ((x_back - mat_points(:,1)) <= (min_left_dist + tol));
        on_left_inner_wall(left_selector) = true;
    end

    on_right_inner_wall = false(NP,1);
    if any(right_candidates)
        right_dist = mat_points(right_candidates,1) - x_front;
        min_right_dist = min(right_dist);
        right_selector = right_candidates & ((mat_points(:,1) - x_front) <= (min_right_dist + tol));
        on_right_inner_wall(right_selector) = true;
    end

    % Exclude top and bottom particles on each wall from weak BC assignment
    if any(on_left_inner_wall)
        left_y = mat_points(on_left_inner_wall,2);
        left_y_min = min(left_y);
        left_y_max = max(left_y);
        left_endpoints = on_left_inner_wall & ...
            ((abs(mat_points(:,2) - left_y_min) <= tol) | (abs(mat_points(:,2) - left_y_max) <= tol));
        on_left_inner_wall(left_endpoints) = false;
    end

    if any(on_right_inner_wall)
        right_y = mat_points(on_right_inner_wall,2);
        right_y_min = min(right_y);
        right_y_max = max(right_y);
        right_endpoints = on_right_inner_wall & ...
            ((abs(mat_points(:,2) - right_y_min) <= tol) | (abs(mat_points(:,2) - right_y_max) <= tol));
        on_right_inner_wall(right_endpoints) = false;
    end

    on_inner_walls = on_left_inner_wall | on_right_inner_wall;

    if BOUNDARY_W.fix_inner_walls_x
        weak_bc_x(on_inner_walls) = int64(1);
        weak_bc_x_val(on_left_inner_wall,1) = BOUNDARY_W.value_left_inner_wall_x;
        weak_bc_x_val(on_right_inner_wall,1) = BOUNDARY_W.value_right_inner_wall_x;
        weak_bc_x_val(on_inner_walls,2) = BOUNDARY_W.penalty_parameter;
    end

    if BOUNDARY_W.fix_inner_walls_y
        weak_bc_y(on_inner_walls) = int64(1);
        weak_bc_y_val(on_inner_walls,1) = BOUNDARY_W.value_inner_walls_y;
        weak_bc_y_val(on_inner_walls,2) = BOUNDARY_W.penalty_parameter;
    end

        fprintf(['Applied weak BC on fracture inner walls: left=%d (ux=%.3e), right=%d (ux=%.3e), ' ...
             'x=%s, y=%s, penalty=%.3e\n'], ...
            sum(on_left_inner_wall), BOUNDARY_W.value_left_inner_wall_x, ...
            sum(on_right_inner_wall), BOUNDARY_W.value_right_inner_wall_x, ...
            bool2str(BOUNDARY_W.fix_inner_walls_x), bool2str(BOUNDARY_W.fix_inner_walls_y), BOUNDARY_W.penalty_parameter);
end

% Particles used to probe load below displacement carriers.
% Select the highest free y-layer below positively prescribed weak_bc_y particles.
is_load_probe = int64(zeros(NP,1));
loaded_y_particles = (weak_bc_y == int64(1)) & (weak_bc_y_val(:,1) > 0);
if any(loaded_y_particles)
    y_loaded = max(mat_points(loaded_y_particles,2));
    tol_probe = max(1e-12, 1e-8 * GRID.hy);
    candidates = (weak_bc_y == int64(0)) & (mat_points(:,2) < (y_loaded - tol_probe));
    if any(candidates)
        y_probe = max(mat_points(candidates,2));
        probe_mask = candidates & (abs(mat_points(:,2) - y_probe) <= tol_probe);
        is_load_probe(probe_mask) = int64(1);
    end
end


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

% Add cave outline (if enabled)
if CAVE.enabled
    theta = linspace(0, 2*pi, 100);
    cave_x = CAVE.center_x + CAVE.radius * cos(theta);
    cave_y = CAVE.center_y + CAVE.radius * sin(theta);
    plot(cave_x, cave_y, 'm-', 'LineWidth', 2, 'DisplayName', 'Cave');
end

% Add tower separation outline (if enabled)
if TOWER_SEPARATION.enabled
    x_back = TOWER_SEPARATION.x_front - TOWER_SEPARATION.aperture_width;
    x_front = TOWER_SEPARATION.x_front;
    y_top = DOMAIN.max_y;
    y_bottom = DOMAIN.max_y - TOWER_SEPARATION.aperture_height;
    
    % Draw the vertical gap region (rectangle)
    gap_x = [x_back, x_front, x_front, x_back, x_back];
    gap_y = [y_bottom, y_bottom, y_top, y_top, y_bottom];
    plot(gap_x, gap_y, 'g-', 'LineWidth', 2, 'DisplayName', 'Tower Separation');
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
if any(y_fixed)
    h1 = scatter(mat_points(y_fixed,1), mat_points(y_fixed,2), 60, 'b', 'filled', 'MarkerEdgeColor', 'k');
    legend_handles(end+1) = h1; legend_entries{end+1} = 'Y-Fixed';
end

% X-fixed particles  
x_fixed = false(NP,1);
if BOUNDARY.fix_bottom_x
    x_fixed = x_fixed | (abs(mat_points(:,2) - min(mat_points(:,2))) < tolerance_y);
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
        "M_p", rho .* gauss_weights, ...
        "rho_p", rho, ...
        "Young_p", E,...
        "Poisson_p", nu,...
        "b_x_p", zeros(NP,1), ...
        "b_y_p", zeros(NP,1), ...
        "t_x_p", zeros(NP,1), ...
        "t_y_p", zeros(NP,1), ...
        "f_ext_x_p", zeros(NP,1), ...
        "f_ext_y_p", zeros(NP,1), ...
        "ph_field_p", zeros(NP,1), ...
         "f_int_x_p",zeros(NP,1), ...
        "f_int_y_p",zeros(NP,1), ...
        "ell0_p", PHASE_FIELD.length_scale * ones(NP,1), ...
        "k_p", PHASE_FIELD.degradation * ones(NP,1), ...
        "Gc_p", PHASE_FIELD.energy_release * ones(NP,1), ...
        "H_p", zeros(NP,1), ...
        "ux_p", zeros(NP,1), ...
        "uy_p", zeros(NP,1), ...
        "eps_xx_p", zeros(NP,1), ...
        "eps_yy_p", zeros(NP,1), ...
        "gamma_xy_p", zeros(NP,1), ...
        "sigma_xx_p", zeros(NP,1), ...
        "sigma_yy_p", zeros(NP,1), ...
        "sigma_xy_p", zeros(NP,1), ...
        "f_ext_penalty_x_p",zeros(NP,1), ...
        "f_ext_penalty_y_p",zeros(NP,1), ...
         "f_int_penalty_x_p",zeros(NP,1), ...
        "f_int_penalty_y_p",zeros(NP,1), ...
         "weak_bc_x_val", weak_bc_x_val(:,1),...
         "weak_bc_x_penalty_param",weak_bc_x_val(:,2),...
        "weak_bc_y_val", weak_bc_y_val(:,1),...
        "weak_bc_y_penalty_param",weak_bc_y_val(:,2)...
    ), ...
    "iprops", struct(...
        "labels", int64(0:NP-1)',...
        "weak_bc_x", weak_bc_x,...
        "weak_bc_y", weak_bc_y,...
        "is_load_probe", is_load_probe...  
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
        "Dux", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "Duy", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "ux", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "uy", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_x_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_y_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_int_x_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_int_y_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ph_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "ph_field_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_penalty_x_g",zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_penalty_y_g",zeros((GRID.Nx+1)*(GRID.Ny+1), 1),...
         "f_int_penalty_x_g",zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_int_penalty_y_g",zeros((GRID.Nx+1)*(GRID.Ny+1), 1)...
    ));

% Export to JSON
json = jsonencode(DATA);
fid = fopen("DATA.json", "w");
fprintf(fid, json);
fclose(fid);

%% =============================================================================
%%                           HELPER FUNCTIONS
%% =============================================================================

function [points, weights] = get_gauss_quadrature(n)
    % Returns Gauss-Legendre quadrature points and weights for [-1, 1] interval
    switch n
        case 1
            points = 0;
            weights = 2;
        case 2
            points = [-1/sqrt(3); 1/sqrt(3)];
            weights = [1; 1];
        case 3
            points = [-sqrt(3/5); 0; sqrt(3/5)];
            weights = [5/9; 8/9; 5/9];
        case 4
            p1 = sqrt((3 - 2*sqrt(6/5))/7);
            p2 = sqrt((3 + 2*sqrt(6/5))/7);
            w1 = (18 + sqrt(30))/36;
            w2 = (18 - sqrt(30))/36;
            points = [-p2; -p1; p1; p2];
            weights = [w2; w1; w1; w2];
        case 5
            p1 = sqrt(5 - 2*sqrt(10/7))/3;
            p2 = sqrt(5 + 2*sqrt(10/7))/3;
            w1 = (322 + 13*sqrt(70))/900;
            w2 = (322 - 13*sqrt(70))/900;
            points = [-p2; -p1; 0; p1; p2];
            weights = [w2; w1; 128/225; w1; w2];
        otherwise
            error('Gauss quadrature only supports 1-5 points');
    end
end

function str = bool2str(val)
    if val, str = 'true'; else str = 'false'; end
end
                    

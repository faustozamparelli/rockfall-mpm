%% MPM Material Point Generator - Compact Version
% Generates material points and boundary conditions for square domain simulation
clear; clc;

%% =============================================================================
%%                              CONFIGURATION
%% =============================================================================

% Domain geometry [mm]
DOMAIN = struct('sizex', 1, 'sizey', 1, 'min_x', 2.e-2, 'min_y', 2.e-2);
DOMAIN.max_x = DOMAIN.min_x + DOMAIN.sizex;
DOMAIN.max_y = DOMAIN.min_y + DOMAIN.sizey;

% Material properties
% NOTE: rho is a placeholder (no density was defined for this case yet) -
% replace with the real material density before running a transient case.
MATERIAL = struct(...
    'test', struct('E', 210, 'nu', 0.30, 'rho', 1.0));

% Discretization parameters
target_cell_size = 4e-3;  % Target square cell size [m] %4e-6
gauss_points = 2;          % Gauss points in 1D formula

% Strongly imposed boundary conditions (on grid nodes)
BOUNDARY_S = struct('fix_bottom_x', true, 'fix_bottom_y', true);

% Weakly imposed boundary conditions (displacement prescribed on particles)
BOUNDARY_W = struct('set_top_x',true, 'value_top_x', 1e-5,...
    'set_top_y',true, 'value_top_y', 0,...
    'set_left_y',true, 'value_left_y', 0,...
    'set_right_y',true, 'value_right_y', 0,...
    'fix_bottom_x',false, 'fix_bottom_y',false, ...
    'set_notch_upper_x', false, 'value_notch_upper_x', 0.0, ...
    'set_notch_lower_x', false, 'value_notch_lower_x', 0.0, ...
    'set_notch_upper_y', false, 'value_notch_upper_y', 0.0, ...
    'set_notch_lower_y', false, 'value_notch_lower_y', 0.0, ...
    'penalty_parameter', 1e7);

NOTCH = struct('type',1,'enabled',true, ...
    'y_location', DOMAIN.min_y + 0.5 * DOMAIN.sizey, ...
    'x_start', DOMAIN.min_x, ...
    'x_end', DOMAIN.min_x + 0.5 * DOMAIN.sizex, ...
    'B', 1e3);
%type=0 notch obtained by removing particles
%type=1 notch induced by initial history field:
%       H_0(x) = B*Gc/(4*l0)*(1 - d(x)/l0)  if d(x) <= l0, else 0
%       with d(x) the distance from the segment (x_start,y_loc)-(x_end,y_loc).
%       Gc/(4*l0) is the H that yields c = 1/2, so B >> 1 gives c_min ~ 1/(1+B).

% Phase field parameters (for fracture mechanics)
PHASE_FIELD = struct('length_scale', 7.5e-3, 'degradation', 0, 'energy_release', 2.7e-3);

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
buffer_cells = 5;% 5;
GRID = struct(...
    'min_x', 0, 'min_y', 0, ...
    'max_x', DOMAIN.max_x + buffer_cells * hx, ...
    'max_y', DOMAIN.max_y + buffer_cells * hy, ...
    'hx', hx, 'hy', hy);
GRID.Nx = round((GRID.max_x - GRID.min_x) / GRID.hx);
GRID.Ny = round((GRID.max_y - GRID.min_y) / GRID.hy);

% Generate material points using Gauss quadrature
[gauss_1d, weights_1d] = get_gauss_quadrature(gauss_points);

% 1) Reference tensor-product rule (defined once)
[Xi, Eta] = ndgrid(gauss_1d(:), gauss_1d(:));          % ng-by-ng
[Wx, Wy]  = ndgrid(weights_1d(:), weights_1d(:));      % ng-by-ng

xi  = Xi(:).';                                          % 1-by-(ng^2)
eta = Eta(:).';
wref = (Wx .* Wy);                                      % ng-by-ng
wref = wref(:);                                         % (ng^2)-by-1
nq = gauss_points^2;

% 2) All cell centers
xc = DOMAIN.min_x + ((1:cells_x) - 0.5) * hx;
yc = DOMAIN.min_y + ((1:cells_y) - 0.5) * hy;
[Xc, Yc] = ndgrid(xc, yc);                              % cells_x-by-cells_y

Xc = Xc(:); Yc = Yc(:);                                 % nCells-by-1
nCells = numel(Xc);

% 3) Map: x = xc + (hx/2)*xi, y = yc + (hy/2)*eta
X = Xc + (hx/2) * xi;                                   % nCells-by-nq
Y = Yc + (hy/2) * eta;

mat_points = [X(:), Y(:)];

% 4) Weights: |J| = hx*hy/4 (constant for rectangles)
jacobian = hx * hy / 4;
% Same layout as X, Y (nCells-by-nq): column q holds weight of Gauss point q,
% so W(:) is ordered like X(:) (cell index fastest)
W = repmat(jacobian * wref.', nCells, 1);
gauss_weights = W(:);

% 5) Optional notch: remove particles in cells that have a vertex on
% y = NOTCH.y_location, from the left boundary up to specimen center.
if NOTCH.enabled
    if NOTCH.type==0
        tol = 1e-12;
        x_center = DOMAIN.min_x + 0.5 * DOMAIN.sizex;
        
        x_left = Xc - 0.5 * hx;
        x_right = Xc + 0.5 * hx;
        y_bottom = Yc - 0.5 * hy;
        y_top = Yc + 0.5 * hy;
        
        has_vertex_on_notch_y = (abs(y_bottom - NOTCH.y_location) < tol) | ...
            (abs(y_top - NOTCH.y_location) < tol);
        in_left_half = x_right <= (x_center + tol);
        notch_cells = has_vertex_on_notch_y & in_left_half;
        
        % Map each generated particle to its parent cell and remove particles
        % that belong to notch cells.
        cell_id = repmat((1:nCells)', 1, nq);
        particle_keep = ~notch_cells(cell_id(:));
        
        mat_points = mat_points(particle_keep, :);
        gauss_weights = gauss_weights(particle_keep);

        H_init = zeros(size(mat_points, 1), 1);

    else % notch induced by initial history field
        p_start = [NOTCH.x_start, NOTCH.y_location];
        p_end   = [NOTCH.x_end,   NOTCH.y_location];

        % Distance of every material point from the notch segment
        d_notch = distance_to_segment(mat_points(:,1), mat_points(:,2), p_start, p_end);

        l0 = PHASE_FIELD.length_scale;
        Gc = PHASE_FIELD.energy_release;

        % Gc/(4*l0) is the history value that gives c = 1/2 for this solver
        % (phase-field eq. reads (1 + 4*l0*(1-k)*H/Gc)*c - 4*l0^2*lap(c) = 1),
        % so B sets how broken the notch is: c_min ~ 1/(1 + B).
        H_init = zeros(size(mat_points, 1), 1);
        in_band = d_notch <=  l0;
        H_init(in_band) = NOTCH.B * Gc / (4 * l0) * (1 -  d_notch(in_band) / l0);

        fprintf('History-field notch: %d particles seeded, max H_0 = %.3e\n', ...
            sum(in_band), max(H_init));
    end

else
    H_init = zeros(size(mat_points, 1), 1);
end

NP = size(mat_points, 1);
fprintf('Generated %d material points\n', NP);

% Setup grid nodes and boundary conditions
x_g = GRID.min_x : GRID.hx : GRID.max_x;
y_g = GRID.min_y : GRID.hy : GRID.max_y;
[Xg, Yg] = meshgrid(x_g, y_g);

strong_bc_x = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));
strong_bc_y = int32(zeros((GRID.Nx+1) * (GRID.Ny+1), 1));

tol_bc = 1e-4;
if BOUNDARY_S.fix_bottom_x
    bottom_nodes = (abs(Yg(:) - DOMAIN.min_y) < tol_bc & Xg(:)>=DOMAIN.min_x & Xg(:)<=DOMAIN.max_x) ;
    strong_bc_x(bottom_nodes) = int32(1);
    strong_bc_x_val(bottom_nodes) = 0;
end
if BOUNDARY_S.fix_bottom_y
    bottom_nodes = (abs(Yg(:) - DOMAIN.min_y) < tol_bc & Xg(:)>=DOMAIN.min_x & Xg(:)<=DOMAIN.max_x) ;
    strong_bc_y(bottom_nodes) = int32(1);
    strong_bc_y_val(bottom_nodes) = 0;
end


weak_bc_x = int64(zeros(NP,1));
weak_bc_y = int64(zeros(NP,1));

weak_bc_x_val=zeros(NP,2);
weak_bc_y_val=zeros(NP,2);

if BOUNDARY_W.set_top_x
    weak_bc_x(mat_points(:,2)==max(mat_points(:,2)))=int64(1);
    weak_bc_x_val(mat_points(:,2)==max(mat_points(:,2)),1)=BOUNDARY_W.value_top_x;
    weak_bc_x_val(mat_points(:,2)==max(mat_points(:,2)),2)=BOUNDARY_W.penalty_parameter;
end

if BOUNDARY_W.set_top_y
    weak_bc_y(mat_points(:,2)==max(mat_points(:,2)))=int64(1);
    weak_bc_y_val(mat_points(:,2)==max(mat_points(:,2)),1)=BOUNDARY_W.value_top_y;
    weak_bc_y_val(mat_points(:,2)==max(mat_points(:,2)),2)=BOUNDARY_W.penalty_parameter;
end

if BOUNDARY_W.fix_bottom_x
    weak_bc_x(mat_points(:,2)==min(mat_points(:,2)))=int64(1);
    weak_bc_x_val(mat_points(:,2)==min(mat_points(:,2)),1)=0;
    weak_bc_x_val(mat_points(:,2)==min(mat_points(:,2)),2)=BOUNDARY_W.penalty_parameter;
end

if BOUNDARY_W.fix_bottom_y
    weak_bc_y(mat_points(:,2)==min(mat_points(:,2)))=int64(1);
    weak_bc_y_val(mat_points(:,2)==min(mat_points(:,2)),1)=0;
    weak_bc_y_val(mat_points(:,2)==min(mat_points(:,2)),2)=BOUNDARY_W.penalty_parameter;
end

% Lateral edges: u_y = 0 (Miehe/Kakouris shear test enforces vertical
% restraint on the whole outer boundary, not just top and bottom).
if BOUNDARY_W.set_left_y
    left_edge = (mat_points(:,1)==min(mat_points(:,1)));
    weak_bc_y(left_edge)=int64(1);
    weak_bc_y_val(left_edge,1)=BOUNDARY_W.value_left_y;
    weak_bc_y_val(left_edge,2)=BOUNDARY_W.penalty_parameter;
end

if BOUNDARY_W.set_right_y
    right_edge = (mat_points(:,1)==max(mat_points(:,1)));
    weak_bc_y(right_edge)=int64(1);
    weak_bc_y_val(right_edge,1)=BOUNDARY_W.value_right_y;
    weak_bc_y_val(right_edge,2)=BOUNDARY_W.penalty_parameter;
end

% Optional weak BCs on notch (fracture) walls
if NOTCH.enabled
    tol = 1e-12;
    x_center = DOMAIN.min_x + 0.5 * DOMAIN.sizex;

    on_notch_span = mat_points(:,1) <= (x_center + tol);
    below_notch = on_notch_span & (mat_points(:,2) < (NOTCH.y_location - tol));
    above_notch = on_notch_span & (mat_points(:,2) > (NOTCH.y_location + tol));

    if any(below_notch) && any(above_notch)
        y_lower_wall = max(mat_points(below_notch,2));
        y_upper_wall = min(mat_points(above_notch,2));

        wall_tol = 1e-10;
        on_lower_wall = below_notch & (abs(mat_points(:,2) - y_lower_wall) < wall_tol);
        on_upper_wall = above_notch & (abs(mat_points(:,2) - y_upper_wall) < wall_tol);

        if BOUNDARY_W.set_notch_upper_x
            weak_bc_x(on_upper_wall) = int64(1);
            weak_bc_x_val(on_upper_wall,1) = BOUNDARY_W.value_notch_upper_x;
            weak_bc_x_val(on_upper_wall,2) = BOUNDARY_W.penalty_parameter;
        end
        if BOUNDARY_W.set_notch_lower_x
            weak_bc_x(on_lower_wall) = int64(1);
            weak_bc_x_val(on_lower_wall,1) = BOUNDARY_W.value_notch_lower_x;
            weak_bc_x_val(on_lower_wall,2) = BOUNDARY_W.penalty_parameter;
        end

        if BOUNDARY_W.set_notch_upper_y
            weak_bc_y(on_upper_wall) = int64(1);
            weak_bc_y_val(on_upper_wall,1) = BOUNDARY_W.value_notch_upper_y;
            weak_bc_y_val(on_upper_wall,2) = BOUNDARY_W.penalty_parameter;
        end
        if BOUNDARY_W.set_notch_lower_y
            weak_bc_y(on_lower_wall) = int64(1);
            weak_bc_y_val(on_lower_wall,1) = BOUNDARY_W.value_notch_lower_y;
            weak_bc_y_val(on_lower_wall,2) = BOUNDARY_W.penalty_parameter;
        end

        %fprintf(['Notch-wall weak BCs: upper=%d particles, lower=%d particles, penalty=%.3e\n'], ...
                %sum(on_upper_wall), sum(on_lower_wall), BOUNDARY_W.penalty_parameter);
    end
end

% Particles used to probe load below displacement carriers.
% Select the highest free y-layer below positively prescribed weak_bc_y particles.
is_load_probe = int64(zeros(NP,1));
loaded_y_particles = (weak_bc_y == int64(1)) & (weak_bc_y_val(:,1) > 0);
if any(loaded_y_particles)
    y_loaded = max(mat_points(loaded_y_particles,2));
    tol_probe = max(1e-12, 1e-8 * hy);
    candidates = (weak_bc_y == int64(0)) & (mat_points(:,2) < (y_loaded - tol_probe));
    if any(candidates)
        y_probe = max(mat_points(candidates,2));
        probe_mask = candidates & (abs(mat_points(:,2) - y_probe) <= tol_probe);
        is_load_probe(probe_mask) = int64(1);
    end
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
        "M_p", MATERIAL.test.rho * gauss_weights, ...
        "rho_p", MATERIAL.test.rho * ones(NP,1), ...
        "Young_p", MATERIAL.test.E*ones(NP,1), ...
        "Poisson_p", MATERIAL.test.nu*ones(NP,1), ...
        "b_x_p", zeros(NP,1), ...
        "b_y_p", zeros(NP,1), ...
        "t_x_p", zeros(NP,1), ...
        "t_y_p", zeros(NP,1), ...
        "f_ext_x_p", zeros(NP,1), ...
        "f_ext_y_p", zeros(NP,1), ...
        "ph_field_p", ones(NP,1), ...
        "ell0_p", PHASE_FIELD.length_scale * ones(NP,1), ...
        "k_p", PHASE_FIELD.degradation * ones(NP,1), ...
        "Gc_p", PHASE_FIELD.energy_release * ones(NP,1), ...
        "H_p", H_init, ...
        "ux_p", zeros(NP,1), ...
        "uy_p", zeros(NP,1), ...
        "vx_p", zeros(NP,1), ...
        "vy_p", zeros(NP,1), ...
        "mom_x_p", zeros(NP,1), ... 
        "mom_y_p", zeros(NP,1), ...
        "Dux_p", zeros(NP,1), ...
        "Duy_p", zeros(NP,1), ...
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
         "f_int_x_p",zeros(NP,1), ...
        "f_int_y_p",zeros(NP,1), ...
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
        "bc_x", strong_bc_x, ...
        "bc_y", strong_bc_y ...
    ), ...
    "grid_vars", struct(...
        "x_g", Xg(:), ...
        "y_g", Yg(:), ...
        "Dux", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "Duy", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "ux", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "uy", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "vx_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "vy_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "mom_x_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "mom_y_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_x_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ext_y_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_int_x_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_int_y_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "f_ph_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "ph_field_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
        "M_g", zeros((GRID.Nx+1)*(GRID.Ny+1), 1), ...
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
function d = distance_to_segment(x, y, p_start, p_end)
    % Distance of each point (x(i), y(i)) from the straight segment p_start-p_end.
    % x, y      : column vectors of coordinates
    % p_start   : [x1 y1] first endpoint of the notch line
    % p_end     : [x2 y2] second endpoint of the notch line
    % d         : column vector, d(i) = dist((x(i),y(i)), segment)
    %
    % The projection parameter t is clamped to [0,1], so points beyond the
    % endpoints measure the distance from the endpoint (rounded crack tip),
    % not from the infinite line.

    vx = p_end(1) - p_start(1);
    vy = p_end(2) - p_start(2);
    len2 = vx^2 + vy^2;

    if len2 < eps
        % Degenerate segment: distance from the single point p_start
        d = sqrt((x - p_start(1)).^2 + (y - p_start(2)).^2);
        return
    end

    % Parametric projection of each point onto the (infinite) line
    t = ((x - p_start(1)) * vx + (y - p_start(2)) * vy) / len2;

    % Clamp to the segment
    t = min(max(t, 0), 1);

    % Closest point on the segment and its distance
    cx = p_start(1) + t * vx;
    cy = p_start(2) + t * vy;

    d = sqrt((x - cx).^2 + (y - cy).^2);
end

function str = bool2str(val)
    if val, str = 'true'; else str = 'false'; end
end
                    

                    

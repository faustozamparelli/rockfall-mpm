%% MPM Material Point Generator - Compact Version
% Generates material points and boundary conditions for square domain simulation
%clear; clc;

% MeshToolbox (repo root) and its subfolders, located relative to this script
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'MeshToolbox_2022d')));

%% =============================================================================
%%                              CONFIGURATION
%% =============================================================================

Hcliff = 15.5;
buffer = 1;
ChalkDomain = regions.rect([Hcliff/2, Hcliff/2+buffer],[Hcliff,Hcliff]) + regions.rect([Hcliff, buffer/2],[2*Hcliff,buffer]) ;



T1= region([Hcliff, Hcliff,Hcliff+1],[buffer,Hcliff/2+buffer,buffer]);
ChalkDomain=ChalkDomain+T1;
T2 = region([Hcliff, Hcliff+sqrt(2),Hcliff+2*sqrt(2)],[buffer,buffer+sqrt(2),buffer]);
ChalkDomain=ChalkDomain-T2;

figure
ChalkDomain.draw
axis equal

cell_size=1/12;
gauss_points = 3;          % Gauss points in 1D formula


xc=cell_size/2:cell_size:2*Hcliff-cell_size/2;
yc=cell_size/2:cell_size:Hcliff+buffer-cell_size/2;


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
[Xc, Yc] = ndgrid(xc, yc);                              % cells_x-by-cells_y

Xc = Xc(:); Yc = Yc(:);                                 % nCells-by-1
nCells = numel(Xc);

% 3) Map: x = xc + (hx/2)*xi, y = yc + (hy/2)*eta
X = Xc + (cell_size/2) * xi;                                   % nCells-by-nq
Y = Yc + (cell_size/2) * eta;

mat_points = [X(:), Y(:)];
% 4) Weights: |J| = hx*hy/4 (constant for rectangles)
jacobian = cell_size * cell_size / 4;
% Same layout as X, Y (nCells-by-nq): column q holds weight of Gauss point q,
% so W(:) is ordered like X(:) (cell index fastest)
W = repmat(jacobian * wref.', nCells, 1);
gauss_weights = W(:);

% Keep only points inside the boundary; apply the same mask to points and weights
inside = inpolygon(mat_points(:,1), mat_points(:,2), ...
                   ChalkDomain.Borders.X, ChalkDomain.Borders.Y);
mat_points    = mat_points(inside, :);
gauss_weights = gauss_weights(inside);

plot(mat_points(:,1),mat_points(:,2),'o');



% Material properties (E = 1GPa is expressed in kN/m^2)
MATERIAL = struct(...
    'chalk', struct('E', 1e5, 'nu', 0.24, 'rho', 1.7));   % rho in t/m^3

% Discretization parameters

% Strongly imposed boundary conditions (on grid nodes)
BOUNDARY_S = struct('fix_bottom_x', true, 'fix_bottom_y', true,...
    'fix_left_x',true, 'fix_right_x',true);

% Phase field parameters (for fracture mechanics) G is kN/m
% energy_release = Gc_I; Gc_II = GcII_over_GcI*Gc_I (1 = single-Gc model)
PHASE_FIELD = struct('length_scale', 0.25, 'degradation', 0, 'energy_release', 4.8e-2, ...
    'GcII_over_GcI', 10);

% Optional pre-existing crack induced by an initial history field along a polyline:
%       H_0(x) = B*Gc/(4*l0)*(1 - d(x)/l0)  if d(x) <= l0, else 0
%       with d(x) the distance from the polyline CRACK.points.
%       Gc/(4*l0) is the H that yields c = 1/2, so B >> 1 gives c_min ~ 1/(1+B).
CRACK = struct('enabled', true, 'B', 1e2);
% Straight crack hinged at the cliff top, see crack_polyline.m.
crack_x_top    = 12.5;   % m, 3 m behind the face
crack_y_bot    = 4.0;    % m, elevation of the tip
crack_tilt_deg = +10;     % deg from vertical, >0 = backwards (tip inland)
% n-by-2 [x y], vertices in order along the crack
CRACK.points = crack_polyline(crack_x_top, Hcliff + buffer, crack_y_bot, crack_tilt_deg, 5);
if any(CRACK.points(:,1) <= 0 | CRACK.points(:,1) >= Hcliff)
    warning('Crack with tilt %.1f deg leaves the cliff body', crack_tilt_deg);
end

g=-9.81;                                % m/s^2

% The solver computes the body force as rho_p*b_p*V_p, so b_p is an acceleration.
% In the kN-m system used for E and Gc, mass is in t (= kN*s^2/m): rho in t/m^3
% and g in m/s^2 give rho*g directly in kN/m^3 (= -16.677), with no conversion.

%% =============================================================================
%%                           COMPUTATION
%% =============================================================================
DOMAIN.max_x=max(ChalkDomain.Borders.X);
DOMAIN.min_x=min(ChalkDomain.Borders.X);

DOMAIN.max_y=max(ChalkDomain.Borders.Y);
DOMAIN.min_y=min(ChalkDomain.Borders.Y);

% Calculate discretization
domain_width = DOMAIN.max_x - DOMAIN.min_x;
domain_height = DOMAIN.max_y - DOMAIN.min_y;
cells_x = round(domain_width / cell_size);
cells_y = round(domain_height / cell_size);
hx = domain_width / cells_x;
hy = domain_height / cells_y;

fprintf('Discretization: %dx%d cells, cell size: %.3fx%.3f m\n', cells_x, cells_y, hx, hy);

% Setup computational grid (with buffer zones)
buffer_cells = 0;
GRID = struct(...
    'min_x', 0, 'min_y', 0, ...
    'max_x', DOMAIN.max_x + buffer_cells * hx, ...
    'max_y', DOMAIN.max_y + buffer_cells * hy, ...
    'hx', hx, 'hy', hy);
GRID.Nx = round((GRID.max_x - GRID.min_x) / GRID.hx);
GRID.Ny = round((GRID.max_y - GRID.min_y) / GRID.hy);

H_init = zeros(size(mat_points, 1), 1);
if CRACK.enabled
    if size(CRACK.points, 1) < 2 || size(CRACK.points, 2) ~= 2
        error('CRACK.points must be an n-by-2 [x y] array with n >= 2');
    end

    % Distance of every material point from the crack polyline
    d_crack = distance_to_polyline(mat_points(:,1), mat_points(:,2), CRACK.points);

    l0 = PHASE_FIELD.length_scale;
    Gc = PHASE_FIELD.energy_release;

    % Gc/(4*l0) is the history value that gives c = 1/2 for this solver
    % (phase-field eq. reads (1 + 4*l0*(1-k)*H/Gc)*c - 4*l0^2*lap(c) = 1),
    % so B sets how broken the crack is: c_min ~ 1/(1 + B).
    in_band = d_crack <= l0;
    H_init(in_band) = CRACK.B * Gc / (4 * l0) * (1 - d_crack(in_band) / l0);

    fprintf('History-field crack: %d particles seeded, max H_0 = %.3e\n', ...
        sum(in_band), max(H_init));

    figure
    scatter(mat_points(:,1), mat_points(:,2), 10, H_init, 'filled'); hold on
    plot(CRACK.points(:,1), CRACK.points(:,2), 'r.-');
    axis equal; colorbar; title('Initial history field H_0');
end
NP = size(mat_points, 1);
fprintf('Generated %d material points\n', NP);

% H = H_I + H_II; the seeded crack is pure mode I
H_I_init  = H_init;
H_II_init = zeros(NP, 1);

% Setup grid nodes and boundary conditions
x_g =GRID.hx*(0:GRID.Nx);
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

if BOUNDARY_S.fix_left_x
    left_nodes = (abs(Xg(:) - DOMAIN.min_x) < tol_bc & Yg(:)>=DOMAIN.min_y & Yg(:)<=DOMAIN.max_y) ;
    strong_bc_x(left_nodes) = int32(1);
    strong_bc_x_val(left_nodes) = 0;
end
if BOUNDARY_S.fix_right_x
    right_nodes = (abs(Xg(:) - DOMAIN.max_x) < tol_bc & Yg(:)>=DOMAIN.min_y & Yg(:)<=DOMAIN.max_y) ;
    strong_bc_x(right_nodes) = int32(1);
    strong_bc_x_val(right_nodes) = 0;
end



weak_bc_x = int64(zeros(NP,1));
weak_bc_y = int64(zeros(NP,1));

weak_bc_x_val=zeros(NP,2);
weak_bc_y_val=zeros(NP,2);



%% =============================================================================
%%                            DATA EXPORT
%% =============================================================================

% Assemble data structure for export
DATA = struct(...
    "num_particles", NP, ...
    "x", mat_points(:,1), ...
    "y", mat_points(:,2), ...
    "dprops", struct(...
        "rho_p", MATERIAL.chalk.rho*ones(NP,1), ...
        "V_p", gauss_weights, ...
        "M_p", MATERIAL.chalk.rho * gauss_weights, ...
        "Young_p", MATERIAL.chalk.E*ones(NP,1), ...
        "Poisson_p", MATERIAL.chalk.nu*ones(NP,1), ...
        "b_x_p", zeros(NP,1), ...
        "b_y_p", g*ones(NP,1), ...
        "t_x_p", zeros(NP,1), ...
        "t_y_p", zeros(NP,1), ...
        "f_ext_x_p", zeros(NP,1), ...
        "f_ext_y_p", zeros(NP,1), ...
        "ph_field_p", ones(NP,1), ...
        "ell0_p", PHASE_FIELD.length_scale * ones(NP,1), ...
        "k_p", PHASE_FIELD.degradation * ones(NP,1), ...
        "Gc_p", PHASE_FIELD.energy_release * ones(NP,1), ...
        "Gc_II_p", PHASE_FIELD.GcII_over_GcI * PHASE_FIELD.energy_release * ones(NP,1), ...
        "H_p", H_init, ...
        "H_I_p", H_I_init, ...
        "H_II_p", H_II_init, ...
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
        "weak_bc_y", weak_bc_y...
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

% Export to gzipped JSON
json = jsonencode(DATA);
fid = fopen("DATA.json", "w");
fprintf(fid, json);
fclose(fid);
gzip("DATA.json");
delete("DATA.json");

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

function d = distance_to_polyline(x, y, P)
    % Distance of each point (x(i), y(i)) from the open polyline with vertices P.
    % P : n-by-2 [x y], consecutive rows joined by straight segments
    d = inf(size(x));
    for k = 1:size(P, 1) - 1
        d = min(d, distance_to_segment(x, y, P(k,:), P(k+1,:)));
    end
end

function str = bool2str(val)
    if val, str = 'true'; else str = 'false'; end
end
                    

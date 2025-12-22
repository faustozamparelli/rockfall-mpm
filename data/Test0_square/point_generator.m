%% test 0: square with two different properties
clear all

% particle data
L=0.9;
min_x=0.3; max_x=0.3+L;
min_y=0.001; max_y=0.0+L;
% Number of Gauss points per cell (ngauss x ngauss points per cell)
ngauss = 2;

% Grid properties - extended beyond material domain
grid_min_x = 0.0;     % Start grid before material (material starts at 0.2)
grid_max_x = 1.5;     % Extend grid beyond material (material ends at 1.2)  
grid_min_y = 0.0;     % Start grid at bottom (material starts at 0.001)
grid_max_y = 1.5;     % Extend grid above material (material ends at 1.001)

Lg_x = grid_max_x - grid_min_x;  % Grid width
Lg_y = grid_max_y - grid_min_y;  % Grid height
Nx = 5;  % More cells to cover larger domain
Ny = 5;  % More cells to cover larger domain
hx = Lg_x / Nx;
hy = Lg_y / Ny;

% Get Gauss quadrature points and weights
[gauss_points_1d, gauss_weights_1d] = get_gauss_quadrature(ngauss);

% Create all Gauss points in each cell
mat_points = [];
gauss_weights = [];

% Only place material points within the material domain
material_Nx = 3;  % Material discretization (not grid discretization)
material_Ny = 3;

for i = 1:material_Nx
    for j = 1:material_Ny
        % Cell boundaries within material domain
        x_left = min_x + (i-1) * (max_x - min_x) / material_Nx;
        x_right = min_x + i * (max_x - min_x) / material_Nx;
        y_bottom = min_y + (j-1) * (max_y - min_y) / material_Ny;
        y_top = min_y + j * (max_y - min_y) / material_Ny;
        
        % Cell center and half-widths
        x_center = (x_left + x_right) / 2;
        y_center = (y_bottom + y_top) / 2;
        dx_half = (x_right - x_left) / 2;
        dy_half = (y_top - y_bottom) / 2;
        
        % Place Gauss points in this cell
        for ig = 1:ngauss
            for jg = 1:ngauss
                % Map from reference [-1,1] to physical coordinates
                x_gauss = x_center + gauss_points_1d(ig) * dx_half;
                y_gauss = y_center + gauss_points_1d(jg) * dy_half;
                
                mat_points = [mat_points; x_gauss, y_gauss];
                
                % Gauss weight for this point 
                % Jacobian transformation from [-1,1]x[-1,1] to physical cell
                jacobian = dx_half * dy_half;  % |J| = dx/2 * dy/2
                weight = jacobian * gauss_weights_1d(ig) * gauss_weights_1d(jg);
                gauss_weights = [gauss_weights; weight];
            end
        end
    end
end

NP=size(mat_points,1);
x_g=0:hx:hx*Nx;
y_g=0:hy:hy*Ny;

[Xg,Yg]=meshgrid(x_g,y_g);

% Quick validation: check total volume
total_domain_volume = (max_x - min_x) * (max_y - min_y);
total_gauss_volume = sum(gauss_weights);
volume_ratio = total_gauss_volume / total_domain_volume;

% Only warn if volume conservation is significantly off
if abs(volume_ratio - 1.0) > 1e-10
    fprintf('Warning: Volume ratio = %.6f (should be 1.0)\n', volume_ratio);
end


%particle properties
Erigid=2e11;
Esoft=1e6;
nu_rigid=0.3;
nu_soft=0.48;
rho_rigid=7800;
rho_soft=1100;
interface=@(x,y)0.3+0.3*x;

issoft=mat_points(:,2)<=interface(mat_points(:,1));
E=Erigid*ones(NP,1);
E(issoft)=Esoft;
nu=nu_rigid*ones(NP,1);
nu(issoft)=nu_soft;
rho=rho_rigid*ones(NP,1);
rho(issoft)=rho_soft;

%phase field parameters
ell0=1e-3;
k=0;
Gc=1;

sigma=zeros(NP,3);
epsilon=zeros(NP,3);

%impose vertical force on upper layer of particles
F=1;
tp_x=zeros(NP,1);
tp_y=zeros(NP,1);
is_upper_layer=(mat_points(:,2)==max(mat_points(:,2)));
tp_y(is_upper_layer)=F;
bp_x=zeros(NP,1);
bp_y=-9.81*rho;

figure
scatter(mat_points(:,1),mat_points(:,2),30,E,'filled')
axis equal
title(sprintf('Material Points at %dx%d Gauss Integration Points per cell', ngauss, ngauss))
xlabel('x')
ylabel('y')
colorbar
colormap(jet)

% Show computational grid lines for reference
hold on
% Vertical grid lines (computational grid)
for i = 0:Nx
    x_line = grid_min_x + i * hx;
    plot([x_line, x_line], [grid_min_y, grid_max_y], 'k-', 'LineWidth', 0.5);
end
% Horizontal grid lines (computational grid)
for j = 0:Ny
    y_line = grid_min_y + j * hy;
    plot([grid_min_x, grid_max_x], [y_line, y_line], 'k-', 'LineWidth', 0.5);
end

% Also show material domain boundary
rectangle('Position', [min_x, min_y, max_x-min_x, max_y-min_y], ...
          'EdgeColor', 'r', 'LineWidth', 2, 'LineStyle', '--');
hold off

% Grid properties already defined above

% Create boundary condition vectors
% bc_x: 0 = free in x-direction, 1 = constrained in x-direction  
% bc_y: 0 = free in y-direction, 1 = constrained in y-direction
bc_x = int32(zeros((Nx+1)*(Ny+1),1));
bc_y = int32(zeros((Nx+1)*(Ny+1),1));

% Mark bottom boundary nodes (y = 0) as constrained in y-direction
y_bottom = 0; 
x_corner=1.5;
y_corner=0;
bc_y(Yg(:)==y_bottom) = int32(1);
bc_x(Xg(:)==x_corner & Yg(:)==y_corner)=int32(1);


DATA=struct("num_particles",NP,...
            "x", mat_points(:,1),...
            "y", mat_points(:,2),...
            "dprops", struct(...
                "V_p", gauss_weights,...
                "Young_p",E,...
                "Poisson_p",nu,...
                "b_x_p", bp_x,...
                "b_y_p", bp_y,...
                "t_x_p",tp_x,...
                "t_y_p",tp_y,...
                "f_ext_x_p", zeros(NP,1),...
                "f_ext_y_p", zeros(NP,1),...
                "ph_field_p",zeros(NP,1),...
                "ell0_p", ell0*ones(NP,1),...
                "k_p",k*ones(NP,1),...
                "Gc_p", Gc*ones(NP,1),...
                "H_p", zeros(NP,1),...
                "phi_p",zeros(NP,1),...
                "ux_p",zeros(NP,1),...
                "uy_p",zeros(NP,1),...
                "eps_xx_p",zeros(NP,1),...
                "eps_yy_p",zeros(NP,1),...
                "gamma_xy_p",zeros(NP,1),...
                  "sigma_xx_p",zeros(NP,1),...
                "sigma_yy_p",zeros(NP,1),...
                "sigma_xy_p",zeros(NP,1)...
            ),...
            "iprops", struct("labels",int64(0:NP-1)'...
               ),...
            "grid_properties", struct(...
                "nx", Nx,...
                "ny",Ny,...
                "hx",hx,...,
                "hy",hy...
                ),...
            "node_info", struct(...
                "bc_x", bc_x,...
                "bc_y", bc_y...
                ),...
            "grid_vars", struct(...
                    "x_g", Xg(:),...
                    "y_g", Yg(:),...
                    "ux", zeros((Nx+1)*(Ny+1),1),...
                    "uy", zeros((Nx+1)*(Ny+1),1),...
                    "f_ext_x_g", zeros((Nx+1)*(Ny+1),1),...
                     "f_ext_y_g", zeros((Nx+1)*(Ny+1),1),...
                    "Fphi_g", zeros((Nx+1)*(Ny+1),1),...
                    "phi_g", zeros((Nx+1)*(Ny+1),1)...
                ));
                
json = jsonencode(DATA);

FID = fopen("DATA.json","w");
fprintf(FID,json);
fclose(FID);

%% Function to get Gauss quadrature points and weights
function [points, weights] = get_gauss_quadrature(ngauss)
    % Returns Gauss-Legendre quadrature points and weights for interval [-1,1]
    % Input: ngauss - number of quadrature points (1-5 supported)
    % Output: points - quadrature points, weights - quadrature weights
    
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
                    

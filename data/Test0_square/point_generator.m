%% test 0: square qith two different properties
addpath(genpath('MeshToolbox_2022d'))
L=1;
min_x=0.5; max_x=0.5+L;
min_y=0.5; max_y=0.5+L;

R=regions.rectN([min_x,min_y],[max_x,max_y]);
Me=mesh2D(R,1e-3);

Npx=100;
Npy=100;
xx=linspace(min_x,max_x,Npx);
yy=linspace(min_y,max_y,Npy);

[XX,YY]=meshgrid(xx,yy);
mat_points=[XX(:),YY(:)];
NP=size(mat_points,1);

Erock=10;
Eclay=1;

nu_rock=0.2;
nu_clay=0.4;
interface=@(x,y)0.5+0.3*x;

isclay=mat_points(:,2)<=interface(mat_points(:,1));
E=Erock*ones(NP,1);
E(isclay)=Eclay;
nu=nu_rock*ones(NP,1);
nu(isclay)=nu_clay;

sigma=zeros(NP,3);
epsilon=zeros(NP,3);

figure
scatter(mat_points(:,1),mat_points(:,2),30,E,'filled')
axis equal



DATA=struct("x_p", mat_points(:,1),...
                    "y_p", mat_points(:,2),...
                    "V_p", ((L^3)/NP)*ones(NP,1),...
                    "Young_p",E,...
                    "Poisson_p",nu,...
                    "stress_p",sigma,...
                    "strain_p", epsilon);
                
                json = jsonencode(DATA);

FID = fopen("DATA.json","w");
fprintf(FID,json);
fclose(FID);
                    

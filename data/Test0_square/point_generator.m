%% test 0: square qith two different properties
L=1;
min_x=0.5; max_x=0.5+L;
min_y=0.5; max_y=0.5+L;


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

%data for the quadgrid
Nx=100;
Ny=100;
hx=0.1;
hy=0.1;



DATA=struct("num_particles",NP,...
            "x", mat_points(:,1),...
            "y", mat_points(:,2),...
            "dprops", struct(...
                "V_p", ((L^3)/NP)*ones(NP,1),...
                "Young_p",E,...
                "Poisson_p",nu,...
                "uxp",zeros(NP,1),...
                "uyp",zeros(NP,1)...
            ),...
            "iprops", struct("labels",int64(0:NP-1)'...
               ),...
            "grid_properties", struct(...
                "nx", Nx,...
                "ny",Ny,...
                "hx",hx,...,
                "hy",hy),...
            "grid_vars", struct(...
                    "ux", zeros((Nx+1)*(Ny+1),1),...
                    "uy", zeros((Nx+1)*(Ny+1),1)...
                ));
                
json = jsonencode(DATA);

FID = fopen("DATA.json","w");
fprintf(FID,json);
fclose(FID);
                    

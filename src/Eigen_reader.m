% Set the data directory
dataDir = '../data/Test0_square/';

% Choose the time and inner iteration to read
time_it = 14; % change as needed
int_it = 0;  % change as needed

% Read res_u
res_u = load([dataDir 'res_u_time' num2str(time_it) '_int' num2str(int_it) '.txt']);

% Read K_global (triplet format)
K_triplets = load([dataDir 'K_global_time' num2str(time_it) '_int' num2str(int_it) '.txt']);
rows = K_triplets(:,1);
cols = K_triplets(:,2);
vals = K_triplets(:,3);

% Determine matrix size (assume max index)
nrows = max(rows);
ncols = max(cols);

% Construct sparse matrix
K_global = sparse(rows, cols, vals, nrows, ncols);

% Now you can use K_global and res_u in MATLAB
disp('K_global size:');
disp(size(K_global));
disp('res_u size:');
disp(size(res_u));
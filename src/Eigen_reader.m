% Script to load Eigen linear-system exports from TWINFALL
% New filename format:
%   <sanitized_prob_name>_step_<time_step>_K.csv
%   <sanitized_prob_name>_step_<time_step>_rhs.csv
%   <sanitized_prob_name>_step_<time_step>_sol.csv

dataDir = '../data/kakouris_1/';
prob_name = 'Elasticity Problem';   % or 'Phase Field Problem'
time_step = 3;

% Match C++ sanitization: replace non-alphanumeric/non-underscore with '_'
safe_name = regexprep(prob_name, '[^A-Za-z0-9_]', '_');
base = [dataDir safe_name '_step_' num2str(time_step)];

% Load rhs and solution vectors
rhs = csvread([base '_rhs.csv']);
sol = csvread([base '_sol.csv']);

% Load sparse matrix K (COO format)
data = csvread([base '_K.csv']);
meta = data(1,:);
rows = meta(1);
cols = meta(2);
entries = data(2:end,:);
K = sparse(entries(:,1), entries(:,2), entries(:,3), rows, cols);
matlab_sol=K\rhs;

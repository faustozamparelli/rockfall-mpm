% Script to load Eigen linear-system exports from TWINFALL
% New filename format:
%   <sanitized_prob_name>_step_<time_step>_K.csv
%   <sanitized_prob_name>_step_<time_step>_rhs.csv
%   <sanitized_prob_name>_step_<time_step>_sol.csv

dataDir = '../data/kakouris_1/data_from_kami_4843_may_newrun/';
prob_name = 'Elasticity Problem';   % or 'Phase Field Problem'
time_step =4842;

% Match C++ sanitization: replace non-alphanumeric/non-underscore with '_'
safe_name = regexprep(prob_name, '[^A-Za-z0-9_]', '_');

figure
for i=1:length(time_step)
base = [dataDir safe_name '_step_' num2str(time_step(i))];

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

%data_penalty=csvread([base '_Kpenalty.csv']);
%meta_penalty = data_penalty(1,:);
%rows = meta_penalty(1);
%cols = meta_penalty(2);
%entries_penalty = data_penalty(2:end,:);
%Kpenalty = sparse(entries_penalty(:,1), entries_penalty(:,2), entries_penalty(:,3), rows, cols);




matlab_sol=K\rhs;

cond(i)=condest(K);

end
semilogy(cond)

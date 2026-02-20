% Script to load Eigen matrices exported to CSV format

dataDir = '../data/kakouris_1/';
time_step = 0;
ext_it = 0;
int_it=0;

% Construct file prefix
prefix = [dataDir 'phasefield_time' num2str(time_step) '_ext' num2str(ext_it) '_int' num2str(int_it)];

% Load dense matrix or vector
f = csvread([prefix '_f.csv']);
%u = csvread([prefix '_u.csv']);

% Load sparse matrix (first line has: rows, cols, nnz)
data = csvread([prefix '_K.csv']);
meta = data(1,:);
rows = meta(1); cols = meta(2); nnz = meta(3);
entries = data(2:end,:);
K = sparse(entries(:,1), entries(:,2), entries(:,3), rows, cols);

% Load sparse matrix (first line has: rows, cols, nnz)
data = csvread([prefix '_Kpenalty.csv']);
meta = data(1,:);
rows = meta(1); cols = meta(2); nnz = meta(3);
entries = data(2:end,:);
Kpenalty = sparse(entries(:,1), entries(:,2), entries(:,3), rows, cols);

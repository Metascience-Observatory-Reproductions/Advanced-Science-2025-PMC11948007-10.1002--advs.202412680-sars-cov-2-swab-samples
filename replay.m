% Regenerate the Age and RT-qPCR Ct columns of Supporting Information Tables S1 and S2
% from MATLAB's default stream (Mersenne Twister, seed 5489) and compare with the
% transcription in table_s1.csv and table_s2.csv. Runs in MATLAB and in GNU Octave.

if exist('OCTAVE_VERSION', 'builtin')
  rand('state', load('mt19937_seed5489_state.txt'));   % Octave: load MATLAB's default state
else
  rng('default');                                      % MATLAB: Mersenne Twister, seed 5489
end

% Draw the stream in order, 141 draws per column.
skip_a     = rand(141, 1);   % draws 0-140: not found in the paper
u_s1_orf1  = rand(141, 1);   % draws 141-281: Table S1 Ct (orf1ab gene)
u_s1_n     = rand(141, 1);   % draws 282-422: Table S1 Ct (N gene)
u_s1_age   = rand(141, 1);   % draws 423-563: Table S1 Age
u_s2_age   = rand(141, 1);   % draws 564-704: Table S2 Age (first 47 used)
skip_b     = rand(123, 1);   % draws 705-827: not found in the paper
u_s2_orf1  = rand(141, 1);   % draws 828-968: Table S2 Ct (orf1ab gene)
u_s2_n     = rand(141, 1);   % draws 969-1109: Table S2 Ct (N gene)

s1_rows = [1:45, 93:107, 120:141];   % Table S1 rows 1-82 (1-based positions in each column)
s2_rows = 1:47;                      % Table S2 rows 1-47

gen1 = [floor(19 + 60 * u_s1_age(s1_rows)), ...
        (1500 + floor(1701 * u_s1_orf1(s1_rows))) / 100, ...
        (1500 + floor(1701 * u_s1_n(s1_rows))) / 100];
gen2 = [floor(19 + 60 * u_s2_age(s2_rows)), ...
        (1500 + floor(1601 * u_s2_orf1(s2_rows))) / 100, ...
        (1500 + floor(1601 * u_s2_n(s2_rows))) / 100];

% Published values: columns No, Age, Ct (orf1ab), Ct (N) read from the CSV files.
fid = fopen('table_s1.csv', 'r');
c = textscan(fid, '%f %s %f %f %f %s', 'Delimiter', ',', 'HeaderLines', 1);
fclose(fid);
pub1 = [c{1}, c{3}, c{4}, c{5}];
fid = fopen('table_s2.csv', 'r');
c = textscan(fid, '%f %s %f %f %f', 'Delimiter', ',', 'HeaderLines', 1);
fclose(fid);
pub2 = [c{1}, c{3}, c{4}, c{5}];

ok1 = abs(pub1(:, 2:4) - gen1) < 1e-9;
ok2 = abs(pub2(:, 2:4) - gen2) < 1e-9;
names = {'Age', 'Ct (orf1ab gene)', 'Ct (N gene)'};
for j = 1:3
  fprintf('Table S1 %s: %d of %d cells reproduced\n', names{j}, sum(ok1(:, j)), size(ok1, 1));
end
for j = 1:3
  fprintf('Table S2 %s: %d of %d cells reproduced\n', names{j}, sum(ok2(:, j)), size(ok2, 1));
end
% Octave/MATLAB randi on the same draws (Table S1 Ct orf1ab column, draws 141-281).
if exist('OCTAVE_VERSION', 'builtin')
  rand('state', load('mt19937_seed5489_state.txt'));
else
  rng('default');
end
skip = rand(141, 1);
ri = randi([1500 3200], 141, 1);
fprintf('randi([1500 3200]) after 141 draws equals 1500 + floor(1701*u) for draws 141-281: %d\n', ...
        isequal(ri, 1500 + floor(1701 * u_s1_orf1)));

n_ok = sum(ok1(:)) + sum(ok2(:));
n_all = numel(ok1) + numel(ok2);
fprintf('%d of %d published Age and Ct cells reproduced in MATLAB/Octave.\n', n_ok, n_all);

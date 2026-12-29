% Read the multi_cilium_io run file with MATLAB alone and plot each cilium's phase
% and tip height. Run the Julia tutorial first: it writes the run file read here.
% MATLAB sees every array in the shape Julia wrote it.

output = fullfile( ...
    fileparts(mfilename('fullpath')), '..', '..', 'data', 'examples', 'multi_cilium_io');
file = fullfile(output, 'row', 'simulation.vtkhdf');

times = h5read(file, '/time');
blob_times = h5read(file, '/blobs/time');
n_blobs = double(h5readatt(file, '/bodies', 'n_blobs'));
% A run killed mid-write can hold more frames than /time or /blobs/time lists.
positions = h5read(file, '/blobs/positions');                   % (3, N * T_b)
positions = reshape(positions(:, 1:n_blobs * numel(blob_times)), 3, n_blobs, []);

groups = string(h5read(file, '/bodies/body_group'));
members = double(h5read(file, '/bodies/body_member'));
phases = zeros(numel(times), numel(groups));
tips = zeros(numel(blob_times), numel(groups));
for k = 1:numel(groups)
    body = char("/bodies/" + groups(k));
    m = members(k);
    names = string(h5readatt(file, body, 'phase_state_names'));
    roles = string(h5read(file, [body '/dof_prescription']));   % (DOFs, members)
    fprintf('%s: a %s, state rows %s, prescribed %s\n', body, ...
        string(h5readatt(file, body, 'body_type')), join(names, ', '), ...
        join(roles(:, m), ', '));
    state = h5read(file, [body '/phase_state']);                % (rows, members, T)
    phases(:, k) = squeeze(state(names == "phase", m, 1:numel(times)));
    first = double(h5read(file, [body '/blob_first']));
    count = double(h5read(file, [body '/blob_count']));
    tips(:, k) = squeeze(positions(3, first(m) + count(m) - 1, :));
end

n = numel(groups);
offsets = 2 * pi * (0:n - 1) / n;
deviation = phases - phases(:, 1) - offsets;
assert(max(abs(deviation(:))) < 1e-8, 'the cilia are not a quarter-cycle apart');
fprintf('all %d cilia stay a quarter-cycle apart\n', n);

fig = figure('Position', [100 100 900 640]);
subplot(2, 1, 1);
plot(times, mod(phases, 2 * pi) / (2 * pi), 'LineWidth', 2);
ylabel('\psi_i / 2\pi');
title('phase of each cilium');
legend("cilium " + (1:n), 'Location', 'northwest', 'Box', 'off');
subplot(2, 1, 2);
plot(blob_times, tips, '-o', 'LineWidth', 2);
xlabel('t');
ylabel('z_{tip}');
title('tip height at the blob frames');
print(fig, fullfile(output, 'figures', 'read_and_plot_matlab.png'), '-dpng', '-r150');

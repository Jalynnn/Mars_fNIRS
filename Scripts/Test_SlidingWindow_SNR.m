%% =========================================================================
%  Test_SlidingWindow_SNR.m
%  Sandbox benchmark comparing static active-task SNR (SNR >= 6.67 / CV <= 15%)
%  against sliding-window SNR across multiple window sizes (50% overlap;
%  prune long channel if > 50% of windows fail). SSCs are excluded from pruning.
%  =========================================================================

fprintf('\n--- Starting Sliding-Window SNR Benchmark ---\n')
clear, clc
warning('off', 'MATLAB:dispatcher:nameConflict');

%% 1. Set MATLAB Paths
addpath(genpath('D:\GitHub\nirs-toolbox'))
addpath('D:\GitHub\spm12')
addpath('D:\GitHub\NIRS_SPM_v4_r1')

%% 2. Load & Sort NIRS Files
fprintf('--- Loading NIRS Files ---\n')
Directory = 'D:\GitHub\Mars_fNIRS\Data\fNIRS';
raw = nirs.io.loadDirectory(Directory, {'Subject'});

subj_names = arrayfun(@(x) x.demographics('Subject'), raw, 'UniformOutput', false);
ptp_num = zeros(length(raw), 1);
for k = 1:length(subj_names)
    token = regexp(subj_names{k}, 'P(?<num>\d+)', 'names');
    if ~isempty(token)
        ptp_num(k) = str2double(token.num);
    else
        ptp_num(k) = k;
    end
end
[~, sort_order] = sort(ptp_num);
raw = raw(sort_order);

%% 3. Attach Demographics Metadata
demo_file = 'D:\GitHub\Mars_fNIRS\Data\Demographics\fnirs_demographics_spy_V5.csv';
demo_table = readtable(demo_file);

for i = 1:length(raw)
    subj_val = raw(i).demographics('Subject');
    matched_id = regexp(subj_val, '(?<=P)\d+', 'match', 'once');
    subj_id = str2double(matched_id);
    row_idx = find(demo_table.participant_id == subj_id, 1);

    if ~isempty(row_idx)
        raw(i).demographics('participant_id') = demo_table.participant_id(row_idx);
        raw(i).demographics('session_id')     = demo_table.session_id(row_idx);
    end
end
fprintf('Loaded and matched %d participants.\n', length(raw));

%% 4. Extract Events (Needed to Define Active Task Slice)
fprintf('--- Extracting Active Task Window Events ---\n')
event_csv_path = 'D:\GitHub\Mars_fNIRS\Data\Events\spy_events_all_sessionsV4.csv';
event_table = readtable(event_csv_path);

for i = 1:length(raw)
    subj_id = strtrim(raw(i).demographics('Subject'));
    match_mask = strcmp(strtrim(event_table.fnirs_folder), subj_id) | ...
        strcmp(strrep(strtrim(event_table.fnirs_folder), '-', '_'), strrep(subj_id, '-', '_'));
    subj_events = event_table(match_mask, :);

    if isempty(subj_events)
        warning('No events found in CSV for "%s". Will fall back to full recording.', subj_id);
        continue;
    end

    individual_events = unique(subj_events.event);
    raw(i).stimulus = Dictionary();

    for e = 1:length(individual_events)
        event_name = individual_events{e};
        event_rows = strcmp(subj_events.event, event_name);
        idx_samples = subj_events.onset_fnirs_index(event_rows);
        dur_seconds = subj_events.duration_s(event_rows);

        valid_mask = (idx_samples >= 1) & (idx_samples <= length(raw(i).time));
        idx_samples = idx_samples(valid_mask);
        dur_seconds = dur_seconds(valid_mask);
        if isempty(idx_samples), continue; end

        stim = nirs.design.StimulusEvents();
        stim.name  = event_name;
        stim.onset = raw(i).time(idx_samples);
        stim.dur   = dur_seconds;
        stim.amp   = ones(size(stim.onset));
        raw(i).stimulus(event_name) = stim;
    end
end

%% 5. Sliding-Window vs. Static SNR Benchmark
fprintf('\n--- Evaluating Static vs. Sliding-Window SNR (Threshold = 6.67 / CV = 15%%) ---\n')

snr_threshold = 6.67;          % CV <= 15%
window_sizes_sec = [5, 10, 15, 30, 60]; % Candidate window durations (seconds)
overlap_frac = 0.50;           % 50% sliding step overlap
max_fail_frac = 0.50;          % Prune channel if > 50% of windows fail

known_short_pairs = [
    4, 16; 6, 17; 7, 18; 8, 19;
    11, 20; 13, 21; 14, 22; 15, 23
];

n_ptps = length(raw);
n_win_configs = length(window_sizes_sec);

% Track surviving long channels per participant: [n_ptps x (1 + n_win_configs)]
% Col 1 = Static baseline; Cols 2..end = window_sizes_sec
surviving_counts = zeros(n_ptps, 1 + n_win_configs);
total_long_per_ptp = zeros(n_ptps, 1);

% Granular channel-by-participant table rows
chan_rows = {};

for i = 1:n_ptps
    s_id = strtrim(raw(i).demographics('Subject'));
    ptp_id = raw(i).demographics('participant_id');
    if isempty(ptp_id), ptp_id = NaN; end
    
    d = raw(i).data;
    fs = raw(i).Fs;
    link = raw(i).probe.link;
    
    % Identify active task slice (first event onset to last event end)
    stims = raw(i).stimulus;
    cond_keys = stims.keys;
    task_onsets = [];
    task_ends = [];
    
    for k = 1:length(cond_keys)
        st = stims(cond_keys{k});
        if ~isempty(st.onset)
            n_pts = length(st.onset);
            durs = st.dur;
            if isscalar(durs)
                durs = repmat(durs, n_pts, 1);
            elseif isempty(durs)
                durs = zeros(n_pts, 1);
            else
                durs = durs(:);
            end
            task_onsets = [task_onsets; st.onset(:)];
            task_ends   = [task_ends; st.onset(:) + durs];
        end
    end
    
    if ~isempty(task_onsets)
        first_sample = max(1, round(min(task_onsets) * fs));
        last_sample  = min(size(d, 1), round(max(task_ends) * fs));
        task_slice   = first_sample:last_sample;
    else
        task_slice   = 1:size(d, 1);
    end
    
    d_active = d(task_slice, :);
    n_samples = size(d_active, 1);
    
    % Identify unique physical source-detector pairs
    [unique_pairs, ~, pair_idx] = unique(link(:, 1:2), 'rows', 'stable');
    num_pairs = size(unique_pairs, 1);
    
    % Flag SSC pairs (never pruned)
    pair_is_short = false(num_pairs, 1);
    for p = 1:num_pairs
        s_val = unique_pairs.source(p);
        d_val = unique_pairs.detector(p);
        if any(known_short_pairs(:, 1) == s_val & known_short_pairs(:, 2) == d_val)
            pair_is_short(p) = true;
        end
    end
    
    long_pair_indices = find(~pair_is_short);
    total_long_per_ptp(i) = length(long_pair_indices);
    
    % --- A. Static Active-Task SNR Baseline ---
    mean_static = mean(d_active, 1);
    std_static  = std(d_active, 0, 1);
    snr_static  = mean_static ./ (std_static + eps);
    
    % --- B. Sliding-Window SNR Across Candidate Window Sizes ---
    win_fail_frac = nan(num_pairs, n_win_configs);
    
    for w_idx = 1:n_win_configs
        w_sec  = window_sizes_sec(w_idx);
        w_samp = max(2, round(w_sec * fs));
        step_samp = max(1, round(w_samp * (1 - overlap_frac)));
        
        if n_samples <= w_samp
            win_starts = 1;
            win_ends   = n_samples;
        else
            win_starts = 1:step_samp:(n_samples - w_samp + 1);
            win_ends   = win_starts + w_samp - 1;
        end
        n_wins = length(win_starts);
        
        % Compute SNR per window across all measurement columns: [n_wins x n_cols]
        snr_windows = zeros(n_wins, size(d_active, 2));
        for w = 1:n_wins
            seg = d_active(win_starts(w):win_ends(w), :);
            mu  = mean(seg, 1);
            sd  = std(seg, 0, 1);
            snr_windows(w, :) = mu ./ (sd + eps);
        end
        
        % Evaluate each long physical pair
        for lp = 1:length(long_pair_indices)
            p = long_pair_indices(lp);
            cols = (pair_idx == p);
            % Window fails if ANY wavelength in that pair falls below 6.67
            win_failed = any(snr_windows(:, cols) < snr_threshold, 2);
            win_fail_frac(p, w_idx) = mean(win_failed);
        end
    end
    
    % Tally results per long channel & record granular rows
    for lp = 1:length(long_pair_indices)
        p = long_pair_indices(lp);
        src = unique_pairs.source(p);
        det = unique_pairs.detector(p);
        cols = (pair_idx == p);
        
        min_snr_stat = min(snr_static(cols));
        keep_static  = double(~any(snr_static(cols) < snr_threshold));
        surviving_counts(i, 1) = surviving_counts(i, 1) + keep_static;
        
        keep_wins = zeros(1, n_win_configs);
        fail_pcts = zeros(1, n_win_configs);
        for w_idx = 1:n_win_configs
            fail_pcts(w_idx) = win_fail_frac(p, w_idx) * 100;
            % Prune if > 50% of windows fail; keep if <= 50% fail
            keep_wins(w_idx) = double(win_fail_frac(p, w_idx) <= max_fail_frac);
            surviving_counts(i, 1 + w_idx) = surviving_counts(i, 1 + w_idx) + keep_wins(w_idx);
        end
        
        row_cell = [{s_id, ptp_id, src, det, sprintf('S%d-D%d', src, det), keep_static, min_snr_stat}, ...
                    num2cell(keep_wins), num2cell(fail_pcts)];
        chan_rows(end+1, :) = row_cell; %#ok<SAGROW>
    end
end

%% 5b. Track Signal Quality Over Time (Sliding Windows & Time Bins)
fprintf('\n--- Evaluating Signal Quality Trajectory Over Time ---\n');

% Choose window size (e.g., 30s with 50% overlap, or loop over window_sizes_sec)
w_sec_traj = 30;
w_samp_traj = max(2, round(w_sec_traj * fs));
step_samp_traj = max(1, round(w_samp_traj * (1 - overlap_frac)));

traj_rows = {};
bin_summary_rows = {};
n_time_bins = 8; % Quartiles of active task time (Q1 = earliest, Q4 = latest)

for i = 1:n_ptps
    s_id = strtrim(raw(i).demographics('Subject'));
    ptp_id = raw(i).demographics('participant_id');
    if isempty(ptp_id), ptp_id = NaN; end

    d = raw(i).data;
    fs_i = raw(i).Fs;
    link = raw(i).probe.link;

    % Active task slice (same logic as Section 5)
    stims = raw(i).stimulus;
    cond_keys = stims.keys;
    task_onsets = [];
    task_ends = [];
    for k = 1:length(cond_keys)
        st = stims(cond_keys{k});
        if ~isempty(st.onset)
            n_pts = length(st.onset);
            durs = st.dur;
            if isscalar(durs)
                durs = repmat(durs, n_pts, 1);
            elseif isempty(durs)
                durs = zeros(n_pts, 1);
            else
                durs = durs(:);
            end
            task_onsets = [task_onsets; st.onset(:)];
            task_ends   = [task_ends; st.onset(:) + durs];
        end
    end

    if ~isempty(task_onsets)
        first_sample = max(1, round(min(task_onsets) * fs_i));
        last_sample  = min(size(d, 1), round(max(task_ends) * fs_i));
        task_slice   = first_sample:last_sample;
    else
        task_slice   = 1:size(d, 1);
    end

    d_active = d(task_slice, :);
    n_samp = size(d_active, 1);
    w_s = max(2, round(w_sec_traj * fs_i));
    st_s = max(1, round(w_s * (1 - overlap_frac)));

    if n_samp <= w_s
        w_starts = 1;
        w_ends = n_samp;
    else
        w_starts = 1:st_s:(n_samp - w_s + 1);
        w_ends = w_starts + w_s - 1;
    end
    n_w = length(w_starts);

    [unique_pairs, ~, pair_idx] = unique(link(:, 1:2), 'rows', 'stable');
    num_pairs = size(unique_pairs, 1);
    pair_is_short = false(num_pairs, 1);
    for p = 1:num_pairs
        if any(known_short_pairs(:, 1) == unique_pairs.source(p) & ...
               known_short_pairs(:, 2) == unique_pairs.detector(p))
            pair_is_short(p) = true;
        end
    end
    long_idx = find(~pair_is_short);

    % Per-window long-channel pass rate and mean minimum SNR across long channels
    win_pass_rate = nan(n_w, 1);
    win_mean_min_snr = nan(n_w, 1);
    win_rel_time_min = nan(n_w, 1);

    for w = 1:n_w
        seg = d_active(w_starts(w):w_ends(w), :);
        mu = mean(seg, 1);
        sd = std(seg, 0, 1);
        snr_w = mu ./ (sd + eps);

        ch_min_snr = zeros(length(long_idx), 1);
        ch_pass = zeros(length(long_idx), 1);
        for lp = 1:length(long_idx)
            p = long_idx(lp);
            cols = (pair_idx == p);
            ch_min_snr(lp) = min(snr_w(cols));
            ch_pass(lp) = double(~any(snr_w(cols) < snr_threshold));
        end

        win_pass_rate(w) = mean(ch_pass) * 100;
        win_mean_min_snr(w) = mean(ch_min_snr);
        win_rel_time_min(w) = ((w_starts(w) + w_ends(w)) / 2) / fs_i / 60;
        win_norm_pos = w / max(n_w, 1); % 0..1 normalized task progress

        traj_rows(end+1, :) = {s_id, ptp_id, w, win_rel_time_min(w), win_norm_pos, ...
            win_pass_rate(w), win_mean_min_snr(w)}; %#ok<SAGROW>
    end

    % Bin windows into quartiles (Q1..Q4) to test monotonic drift over time
    q_edges = linspace(0, 1, n_time_bins + 1);
    norm_positions = (1:n_w) / max(n_w, 1);
    for b = 1:n_time_bins
        if b < n_time_bins
            in_bin = (norm_positions >= q_edges(b)) & (norm_positions < q_edges(b+1));
        else
            in_bin = (norm_positions >= q_edges(b)) & (norm_positions <= q_edges(b+1));
        end
        if any(in_bin)
            bin_summary_rows(end+1, :) = {s_id, ptp_id, b, ...
                mean(win_pass_rate(in_bin), 'omitnan'), ...
                mean(win_mean_min_snr(in_bin), 'omitnan')}; %#ok<SAGROW>
        end
    end
end

traj_tbl = cell2table(traj_rows, 'VariableNames', ...
    {'Subject', 'Participant_ID', 'Window_Idx', 'Elapsed_Min', 'Norm_Progress', 'LongChan_PassPct', 'Mean_Min_SNR'});
bin_tbl = cell2table(bin_summary_rows, 'VariableNames', ...
    {'Subject', 'Participant_ID', 'Time_Quartile', 'Mean_LongChan_PassPct', 'Mean_Min_SNR'});

out_dir = 'D:\GitHub\Mars_fNIRS\Output\Experiments\SlidingWindow_SNR';

% Export trajectory and quartile CSVs
traj_csv = fullfile(out_dir, sprintf('SlidingWindow_SNR_Trajectory_%ds.csv', w_sec_traj));
bin_csv  = fullfile(out_dir, sprintf('SlidingWindow_SNR_Quartiles_%ds.csv', w_sec_traj));
writetable(traj_tbl, traj_csv);
writetable(bin_tbl, bin_csv);

% Print group-level quartile trend & Spearman correlation with elapsed/normalized progress
fprintf('\n--- Group Quality Across Normalized Task Quartiles (Q1 = Start -> Q4 = End, %ds Win) ---\n', w_sec_traj);
for b = 1:n_time_bins
    rows_b = bin_tbl(bin_tbl.Time_Quartile == b, :);
    fprintf('  Q%d: Mean Pass%% = %.2f%% (SD = %.2f) | Mean Min-SNR = %.2f (SD = %.2f)\n', ...
        b, mean(rows_b.Mean_LongChan_PassPct, 'omitnan'), std(rows_b.Mean_LongChan_PassPct, 0, 'omitnan'), ...
        mean(rows_b.Mean_Min_SNR, 'omitnan'), std(rows_b.Mean_Min_SNR, 0, 'omitnan'));
end

[rho_pass, p_pass] = corr(traj_tbl.Norm_Progress, traj_tbl.LongChan_PassPct, ...
    'Type', 'Spearman', 'Rows', 'complete');
[rho_snr, p_snr] = corr(traj_tbl.Norm_Progress, traj_tbl.Mean_Min_SNR, ...
    'Type', 'Spearman', 'Rows', 'complete');
fprintf('Spearman trend over task progress: Pass%% rho = %.3f (p = %.4g) | Min-SNR rho = %.3f (p = %.4g)\n', ...
    rho_pass, p_pass, rho_snr, p_snr);
fprintf('Saved Trajectory CSV: %s\nSaved Quartiles CSV:  %s\n', traj_csv, bin_csv);

%% 5c. Plot Signal Quality Trajectory Over Time
fprintf('\n--- Plotting Signal Quality Trajectory Over Time ---\n');

fig = figure('Name', 'SNR Quality Over Time', 'Color', 'w', ...
    'Position', [100, 100, 1300, 420]);

% --- Panel 1: Pass % & Mean Min-SNR across Normalized Task Progress (0..1) ---
subplot(1, 3, 1);
n_prog_bins = 10;
edges_p = linspace(0, 1, n_prog_bins + 1);
centers_p = (edges_p(1:end-1) + edges_p(2:end)) / 2;
mean_pass_p = nan(n_prog_bins, 1);
sem_pass_p  = nan(n_prog_bins, 1);
mean_snr_p  = nan(n_prog_bins, 1);

for b = 1:n_prog_bins
    if b < n_prog_bins
        mask = (traj_tbl.Norm_Progress >= edges_p(b)) & (traj_tbl.Norm_Progress < edges_p(b+1));
    else
        mask = (traj_tbl.Norm_Progress >= edges_p(b)) & (traj_tbl.Norm_Progress <= edges_p(b+1));
    end
    vals_pass = traj_tbl.LongChan_PassPct(mask);
    vals_snr  = traj_tbl.Mean_Min_SNR(mask);
    mean_pass_p(b) = mean(vals_pass, 'omitnan');
    sem_pass_p(b)  = std(vals_pass, 0, 'omitnan') ./ sqrt(max(sum(~isnan(vals_pass)), 1));
    mean_snr_p(b)  = mean(vals_snr, 'omitnan');
end

yyaxis left;
errorbar(centers_p, mean_pass_p, sem_pass_p, '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
ylabel('Long-Channel Pass % (SNR \ge 6.67)');
ylim([0, 100]);

yyaxis right;
plot(centers_p, mean_snr_p, '-s', 'LineWidth', 1.5, 'MarkerSize', 5);
ylabel('Mean Min-SNR Across Long Channels');

xlabel('Normalized Active Task Progress (0 = Start, 1 = End)');
title(sprintf('Quality vs. Task Progress (%ds Win)', w_sec_traj));
grid on;
legend({'Pass % (\pm SEM)', 'Mean Min-SNR'}, 'Location', 'best');

% --- Panel 2: Pass % & Mean Min-SNR across Elapsed Active Minutes ---
subplot(1, 3, 2);
max_min = max(traj_tbl.Elapsed_Min, [], 'omitnan');
edges_t = linspace(0, max(max_min, 1), 10);
centers_t = (edges_t(1:end-1) + edges_t(2:end)) / 2;
mean_pass_t = nan(length(centers_t), 1);
mean_snr_t  = nan(length(centers_t), 1);

for b = 1:length(centers_t)
    if b < length(centers_t)
        mask = (traj_tbl.Elapsed_Min >= edges_t(b)) & (traj_tbl.Elapsed_Min < edges_t(b+1));
    else
        mask = (traj_tbl.Elapsed_Min >= edges_t(b)) & (traj_tbl.Elapsed_Min <= edges_t(b+1));
    end
    mean_pass_t(b) = mean(traj_tbl.LongChan_PassPct(mask), 'omitnan');
    mean_snr_t(b)  = mean(traj_tbl.Mean_Min_SNR(mask), 'omitnan');
end

yyaxis left;
plot(centers_t, mean_pass_t, '-o', 'LineWidth', 1.5, 'MarkerSize', 5);
ylabel('Long-Channel Pass %');
ylim([0, 100]);

yyaxis right;
plot(centers_t, mean_snr_t, '-s', 'LineWidth', 1.5, 'MarkerSize', 5);
ylabel('Mean Min-SNR');

xlabel('Elapsed Active Task Time (min)');
title('Quality vs. Elapsed Active Time');
grid on;
legend({'Mean Pass %', 'Mean Min-SNR'}, 'Location', 'best');

% --- Panel 3: Quartile Bar Summary (Q1 -> Q4) ---
subplot(1, 3, 3);
q_means = nan(n_time_bins, 1);
q_sems  = nan(n_time_bins, 1);
for b = 1:n_time_bins
    vals = bin_tbl.Mean_LongChan_PassPct(bin_tbl.Time_Quartile == b);
    q_means(b) = mean(vals, 'omitnan');
    q_sems(b)  = std(vals, 0, 'omitnan') ./ sqrt(max(sum(~isnan(vals)), 1));
end

bar(1:n_time_bins, q_means, 0.55);
hold on;
errorbar(1:n_time_bins, q_means, q_sems, '.k', 'LineWidth', 1.2);
hold off;

xticks(1:n_time_bins);
xticklabels({'Q1 (Start)', 'Q2', 'Q3', 'Q4 (End)'});
ylabel('Mean Long-Channel Pass % (\pm SEM)');
ylim([0, 100]);
title('Quartile Pass Rate Comparison');
grid on;

sgtitle(sprintf('fNIRS Signal Quality Over Time (Threshold: SNR \\ge 6.67 / CV \\le 15%%, %ds Windows)', w_sec_traj));

traj_fig_path = fullfile(out_dir, sprintf('SlidingWindow_SNR_OverTime_%ds.png', w_sec_traj));
saveas(fig, traj_fig_path);
fprintf('Saved Trajectory Plot: %s\n', traj_fig_path);

%% 5d. Over-Time Quality Visualizations (Options A, B, C + Elapsed Time & Completion Bins)
fprintf('\n--- Generating Over-Time Quality Visualizations ---\n');

if ~exist('n_time_bins', 'var') || isempty(n_time_bins)
    n_time_bins = 8;
end

bin_labels = arrayfun(@(b) sprintf('Q%d', b), 1:n_time_bins, 'UniformOutput', false);

% Red -> Yellow -> Green colormap (red = worse quality, green = higher quality)
n_c = 256;
half_c = floor(n_c / 2);
cmap_ryg = [ ...
    [linspace(0.85, 0.98, half_c)', linspace(0.22, 0.88, half_c)', linspace(0.20, 0.30, half_c)']; ...
    [linspace(0.98, 0.16, n_c - half_c)', linspace(0.88, 0.68, n_c - half_c)', linspace(0.30, 0.34, n_c - half_c)'] ...
];

% Sort participants by numeric Participant_ID ascending (1 at top)
ptp_labels = arrayfun(@(x) strtrim(raw(x).demographics('Subject')), 1:n_ptps, 'UniformOutput', false);
ptp_num_key = nan(n_ptps, 1);
for i = 1:n_ptps
    pid = raw(i).demographics('participant_id');
    if isempty(pid) || ~isnumeric(pid) || isnan(pid)
        tok = regexp(ptp_labels{i}, 'P(?<num>\d+(\.\d+)?)', 'names');
        if ~isempty(tok)
            pid = str2double(tok.num);
        else
            pid = NaN;
        end
    end
    ptp_num_key(i) = pid;
end
[~, sort_idx] = sort(ptp_num_key, 'ascend', 'MissingPlacement', 'last');
y_labels_sorted = strrep(ptp_labels(sort_idx), '_', '\_');

% --- Load Channel -> ROI lookup & build per-participant, per-bin, per-ROI pass % ---
roi_lookup_path = 'D:\GitHub\Mars_fNIRS\Output\GroupLevel\Track1_Channel_Long_Table.csv';
ch_to_roi = containers.Map('KeyType', 'char', 'ValueType', 'char');

if exist(roi_lookup_path, 'file')
    t1_tbl = readtable(roi_lookup_path);
    if all(ismember({'Source', 'Detector', 'ROI'}, t1_tbl.Properties.VariableNames))
        for r = 1:height(t1_tbl)
            key_str = sprintf('S%d-D%d', t1_tbl.Source(r), t1_tbl.Detector(r));
            if ~isKey(ch_to_roi, key_str)
                ch_to_roi(key_str) = char(string(t1_tbl.ROI(r)));
            end
        end
    end
end

roi_bin_rows = {};
for i = 1:n_ptps
    s_id = ptp_labels{i};
    d = raw(i).data;
    fs_i = raw(i).Fs;
    link = raw(i).probe.link;

    stims = raw(i).stimulus;
    cond_keys = stims.keys;
    task_onsets = [];
    task_ends = [];
    for k = 1:length(cond_keys)
        st = stims(cond_keys{k});
        if ~isempty(st.onset)
            n_pts = length(st.onset);
            durs = st.dur;
            if isscalar(durs)
                durs = repmat(durs, n_pts, 1);
            elseif isempty(durs)
                durs = zeros(n_pts, 1);
            else
                durs = durs(:);
            end
            task_onsets = [task_onsets; st.onset(:)];
            task_ends   = [task_ends; st.onset(:) + durs];
        end
    end

    if ~isempty(task_onsets)
        first_sample = max(1, round(min(task_onsets) * fs_i));
        last_sample  = min(size(d, 1), round(max(task_ends) * fs_i));
        task_slice   = first_sample:last_sample;
    else
        task_slice   = 1:size(d, 1);
    end

    d_active = d(task_slice, :);
    n_samp = size(d_active, 1);
    w_s = max(2, round(w_sec_traj * fs_i));
    st_s = max(1, round(w_s * (1 - overlap_frac)));

    if n_samp <= w_s
        w_starts = 1;
        w_ends = n_samp;
    else
        w_starts = 1:st_s:(n_samp - w_s + 1);
        w_ends = w_starts + w_s - 1;
    end
    n_w = length(w_starts);

    [unique_pairs, ~, pair_idx] = unique(link(:, 1:2), 'rows', 'stable');
    num_pairs = size(unique_pairs, 1);
    pair_is_short = false(num_pairs, 1);
    pair_rois = repmat({'Unassigned'}, num_pairs, 1);

    for p = 1:num_pairs
        s_val = unique_pairs.source(p);
        d_val = unique_pairs.detector(p);
        if any(known_short_pairs(:, 1) == s_val & known_short_pairs(:, 2) == d_val)
            pair_is_short(p) = true;
        end
        lbl = sprintf('S%d-D%d', s_val, d_val);
        if isKey(ch_to_roi, lbl)
            pair_rois{p} = ch_to_roi(lbl);
        end
    end

    long_idx = find(~pair_is_short);
    long_rois = pair_rois(long_idx);
    uniq_rois = unique(long_rois, 'stable');

    ch_pass_win = nan(n_w, length(long_idx));
    for w = 1:n_w
        seg = d_active(w_starts(w):w_ends(w), :);
        snr_w = mean(seg, 1) ./ (std(seg, 0, 1) + eps);
        for lp = 1:length(long_idx)
            cols = (pair_idx == long_idx(lp));
            ch_pass_win(w, lp) = double(~any(snr_w(cols) < snr_threshold));
        end
    end

    q_edges = linspace(0, 1, n_time_bins + 1);
    norm_pos = (1:n_w) / max(n_w, 1);
    for b = 1:n_time_bins
        if b < n_time_bins
            in_q = (norm_pos >= q_edges(b)) & (norm_pos < q_edges(b+1));
        else
            in_q = (norm_pos >= q_edges(b)) & (norm_pos <= q_edges(b+1));
        end
        for r_i = 1:length(uniq_rois)
            r_name = uniq_rois{r_i};
            if strcmpi(r_name, 'Unassigned'), continue; end
            r_mask = strcmp(long_rois, r_name);
            if any(in_q) && any(r_mask)
                pct_val = mean(ch_pass_win(in_q, r_mask), 'all', 'omitnan') * 100;
            else
                pct_val = NaN;
            end
            roi_bin_rows(end+1, :) = {s_id, string(r_name), b, pct_val}; %#ok<SAGROW>
        end
    end
end

roi_bin_tbl = cell2table(roi_bin_rows, ...
    'VariableNames', {'Subject', 'ROI', 'Time_Bin', 'Mean_PassPct'});

% Build [n_ptps x n_time_bins] matrices sorted by Participant_ID ascending (1 at top)
pass_mat = nan(n_ptps, n_time_bins);
snr_mat  = nan(n_ptps, n_time_bins);
b_edges  = linspace(0, 1, n_time_bins + 1);

for r_pos = 1:n_ptps
    orig_i = sort_idx(r_pos);
    sub_rows = traj_tbl(strcmp(traj_tbl.Subject, ptp_labels{orig_i}), :);
    if isempty(sub_rows), continue; end
    for b = 1:n_time_bins
        if b < n_time_bins
            m_b = (sub_rows.Norm_Progress >= b_edges(b)) & (sub_rows.Norm_Progress < b_edges(b+1));
        else
            m_b = (sub_rows.Norm_Progress >= b_edges(b)) & (sub_rows.Norm_Progress <= b_edges(b+1));
        end
        if any(m_b)
            pass_mat(r_pos, b) = mean(sub_rows.LongChan_PassPct(m_b), 'omitnan');
            snr_mat(r_pos, b)  = mean(sub_rows.Mean_Min_SNR(m_b), 'omitnan');
        end
    end
end

% --- OPTION A: Participant x Time Bin (Passing Channels % & Mean Min-SNR) ---
fig_a = figure('Name', 'Participant x Time Bin Quality', 'Color', 'w', ...
    'Position', [80, 80, 1150, 680]);

subplot(1, 2, 1);
imagesc(1:n_time_bins, 1:n_ptps, pass_mat, [0, 100]);
colormap(gca, cmap_ryg);
cb_a1 = colorbar;
cb_a1.Label.String = 'Passing Long Channels (%)  [Red = Worse]';
cb_a1.Label.FontSize = 10;
xticks(1:n_time_bins);
xticklabels(bin_labels);
yticks(1:n_ptps);
yticklabels(y_labels_sorted);
set(gca, 'FontSize', 7);
xlabel('Task Time Bin');
ylabel('Participant ID');
title('Passing Long Channels (%) Over Time');

subplot(1, 2, 2);
imagesc(1:n_time_bins, 1:n_ptps, snr_mat);
colormap(gca, cmap_ryg);
cb_a2 = colorbar;
cb_a2.Label.String = 'Mean Min-SNR  [Red = Lower SNR]';
cb_a2.Label.FontSize = 10;
xticks(1:n_time_bins);
xticklabels(bin_labels);
yticks(1:n_ptps);
yticklabels(y_labels_sorted);
set(gca, 'FontSize', 7);
xlabel('Task Time Bin');
ylabel('Participant ID');
title('Mean Min-SNR Over Time');

sgtitle(sprintf('Participant Quality Over Time (%ds Windows)', w_sec_traj));
saveas(fig_a, fullfile(out_dir, sprintf('OptionA_PtpByBin_%dbins_%ds.png', n_time_bins, w_sec_traj)));

% --- OPTION B: Participant x (Region x Time Bin) with ROI Dividers (No Unassigned) ---
rois_present = unique(roi_bin_tbl.ROI, 'stable');
rois_present(strcmpi(string(rois_present), "Unassigned")) = [];
n_rois = length(rois_present);
n_cols_b = n_rois * n_time_bins;
block_mat = nan(n_ptps, n_cols_b);
x_ticks_b = 1:n_cols_b;
x_lbls_b  = cell(1, n_cols_b);

for r_i = 1:n_rois
    r_name = rois_present(r_i);
    for b = 1:n_time_bins
        col_idx = (r_i - 1) * n_time_bins + b;
        x_lbls_b{col_idx} = bin_labels{b};
        for p_row = 1:n_ptps
            orig_i = sort_idx(p_row);
            m = strcmp(roi_bin_tbl.Subject, ptp_labels{orig_i}) & ...
                (roi_bin_tbl.ROI == r_name) & ...
                (roi_bin_tbl.Time_Bin == b);
            if any(m)
                block_mat(p_row, col_idx) = mean(roi_bin_tbl.Mean_PassPct(m), 'omitnan');
            end
        end
    end
end

fig_b = figure('Name', 'Participant x Region x Time Bin', 'Color', 'w', ...
    'Position', [100, 100, 1380, 700]);
imagesc(1:n_cols_b, 1:n_ptps, block_mat, [0, 100]);
colormap(gca, cmap_ryg);
cb_b = colorbar;
cb_b.Label.String = 'Passing Long Channels (%)  [Red = Worse]';
cb_b.Label.FontSize = 11;
xticks(x_ticks_b);
xticklabels(x_lbls_b);
yticks(1:n_ptps);
yticklabels(y_labels_sorted);
set(gca, 'FontSize', 7);
xlabel('Region & Task Time Bin');
ylabel('Participant ID');
title(sprintf('Passing Long Channels (%%) by Region & Time (%ds Windows)', w_sec_traj));

hold on;
for r_i = 1:n_rois
    r_name = rois_present(r_i);
    c_start = (r_i - 1) * n_time_bins + 0.5;
    c_mid   = (r_i - 1) * n_time_bins + (n_time_bins + 1) / 2;
    if r_i > 1
        xline(c_start, '-k', 'LineWidth', 1.8);
    end
    text(c_mid, -0.8, strrep(char(r_name), '_', '\_'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontWeight', 'bold', 'FontSize', 8, 'Clipping', 'off');
end
hold off;

saveas(fig_b, fullfile(out_dir, sprintf('OptionB_PtpByRegionBin_%dbins_%ds.png', n_time_bins, w_sec_traj)));

% --- OPTION C: Dual View (Passing Channels Heatmap + Group Mean Trajectory) ---
fig_c = figure('Name', 'Dual Heatmap + Group Trajectory', 'Color', 'w', ...
    'Position', [120, 120, 1300, 580]);

subplot(1, 2, 1);
imagesc(1:n_time_bins, 1:n_ptps, pass_mat, [0, 100]);
colormap(gca, cmap_ryg);
cb_c = colorbar;
cb_c.Label.String = 'Passing Long Channels (%)  [Red = Worse]';
cb_c.Label.FontSize = 11;
xticks(1:n_time_bins);
xticklabels(bin_labels);
yticks(1:n_ptps);
yticklabels(y_labels_sorted);
set(gca, 'FontSize', 7);
xlabel('Task Time Bin');
ylabel('Participant ID');
title('Passing Long Channels (%)');

subplot(1, 2, 2);
n_prog_bins = 10;
edges_p = linspace(0, 1, n_prog_bins + 1);
centers_p = (edges_p(1:end-1) + edges_p(2:end)) / 2;
mean_pass_p = nan(n_prog_bins, 1);
sem_pass_p  = nan(n_prog_bins, 1);
mean_snr_p  = nan(n_prog_bins, 1);

for b = 1:n_prog_bins
    if b < n_prog_bins
        mask = (traj_tbl.Norm_Progress >= edges_p(b)) & (traj_tbl.Norm_Progress < edges_p(b+1));
    else
        mask = (traj_tbl.Norm_Progress >= edges_p(b)) & (traj_tbl.Norm_Progress <= edges_p(b+1));
    end
    vp = traj_tbl.LongChan_PassPct(mask);
    vs = traj_tbl.Mean_Min_SNR(mask);
    mean_pass_p(b) = mean(vp, 'omitnan');
    sem_pass_p(b)  = std(vp, 0, 'omitnan') ./ sqrt(max(sum(~isnan(vp)), 1));
    mean_snr_p(b)  = mean(vs, 'omitnan');
end

yyaxis left;
errorbar(centers_p, mean_pass_p, sem_pass_p, '-o', 'LineWidth', 1.5);
ylabel('Passing Long Channels (%) +- SEM');
ylim([0, 100]);

yyaxis right;
plot(centers_p, mean_snr_p, '-s', 'LineWidth', 1.5);
ylabel('Mean Min-SNR');

xlabel('Normalized Task Progress (0 = Start, 1 = End)');
title('Group Mean Trajectory Over Time');
grid on;
legend({'Passing Long Channels (%)', 'Mean Min-SNR'}, 'Location', 'best');

sgtitle(sprintf('Cohort Quality Overview (%ds Windows)', w_sec_traj));
saveas(fig_c, fullfile(out_dir, sprintf('OptionC_DualOverview_%dbins_%ds.png', n_time_bins, w_sec_traj)));

% --- Elapsed Time: Passing Long Channels (%) Without Event Markers ---
fig_t = figure('Name', 'Passing Long Channels Over Elapsed Time', 'Color', 'w', ...
    'Position', [90, 80, 1250, 720]);
ax1 = axes(fig_t);
colormap(ax1, cmap_ryg);
clim(ax1, [0, 100]);
hold(ax1, 'on');

max_sec = 0;
for r_pos = 1:n_ptps
    orig_i = sort_idx(r_pos);
    sub_rows = traj_tbl(strcmp(traj_tbl.Subject, ptp_labels{orig_i}), :);
    if isempty(sub_rows), continue; end

    t_sec = sub_rows.Elapsed_Min * 60;
    pass_vals = sub_rows.LongChan_PassPct;
    max_sec = max(max_sec, max(t_sec, [], 'omitnan'));

    valid_w = ~isnan(t_sec) & ~isnan(pass_vals);
    if any(valid_w)
        v_t = t_sec(valid_w);
        v_p = max(0, min(100, pass_vals(valid_w)));
        c_idx = round((v_p / 100) * (n_c - 1)) + 1;
        scatter(ax1, v_t, repmat(r_pos, size(v_t)), 28, cmap_ryg(c_idx, :), 's', 'filled', ...
            'MarkerEdgeColor', 'none');
    end
end

set(ax1, 'YDir', 'reverse');
yticks(ax1, 1:n_ptps);
yticklabels(ax1, y_labels_sorted);
set(ax1, 'FontSize', 7);
xlim(ax1, [0, max(max_sec, 1)]);
ylim(ax1, [0.5, n_ptps + 0.5]);
xlabel(ax1, 'Elapsed Active Time (Seconds from Task Start)');
ylabel(ax1, 'Participant ID');
title(ax1, sprintf('Passing Long Channels (%%) Over Elapsed Time (%ds Windows)', w_sec_traj));
cb_t = colorbar(ax1);
cb_t.Label.String = 'Passing Long Channels (%)  [Red = Worse, Green = Better]';
cb_t.Label.FontSize = 11;
grid(ax1, 'on');
hold(ax1, 'off');

saveas(fig_t, fullfile(out_dir, sprintf('SNR_ElapsedTime_PassPct_PerPtp_%ds.png', w_sec_traj)));

% --- Elapsed Time: Mean Min-SNR ---
fig_snr_t = figure('Name', 'Mean Min-SNR Over Elapsed Time', 'Color', 'w', ...
    'Position', [100, 90, 1250, 720]);
ax_s = axes(fig_snr_t);
colormap(ax_s, cmap_ryg);

all_snr_vals = traj_tbl.Mean_Min_SNR(~isnan(traj_tbl.Mean_Min_SNR));
if isempty(all_snr_vals)
    snr_clim = [0, 20];
else
    snr_low  = min(snr_threshold, prctile(all_snr_vals, 5));
    snr_high = max(snr_threshold + 1, prctile(all_snr_vals, 95));
    snr_clim = [snr_low, snr_high];
end
clim(ax_s, snr_clim);
hold(ax_s, 'on');

for r_pos = 1:n_ptps
    orig_i = sort_idx(r_pos);
    sub_rows = traj_tbl(strcmp(traj_tbl.Subject, ptp_labels{orig_i}), :);
    if isempty(sub_rows), continue; end

    t_sec = sub_rows.Elapsed_Min * 60;
    snr_vals = sub_rows.Mean_Min_SNR;
    valid_w = ~isnan(t_sec) & ~isnan(snr_vals);
    if any(valid_w)
        v_t = t_sec(valid_w);
        v_s = sub_rows.Mean_Min_SNR(valid_w);
        norm_s = max(0, min(1, (v_s - snr_clim(1)) / max(snr_clim(2) - snr_clim(1), eps)));
        c_idx = round(norm_s * (n_c - 1)) + 1;
        scatter(ax_s, v_t, repmat(r_pos, size(v_t)), 28, cmap_ryg(c_idx, :), 's', 'filled', ...
            'MarkerEdgeColor', 'none');
    end
end

set(ax_s, 'YDir', 'reverse');
yticks(ax_s, 1:n_ptps);
yticklabels(ax_s, y_labels_sorted);
set(ax_s, 'FontSize', 7);
xlim(ax_s, [0, max(max_sec, 1)]);
ylim(ax_s, [0.5, n_ptps + 0.5]);
xlabel(ax_s, 'Elapsed Active Time (Seconds from Task Start)');
ylabel(ax_s, 'Participant ID');
title(ax_s, sprintf('Mean Min-SNR Over Elapsed Time (%ds Windows)', w_sec_traj));
cb_s = colorbar(ax_s);
cb_s.Label.String = 'Mean Min-SNR Across Long Channels  [Red = Lower SNR]';
cb_s.Label.FontSize = 11;
grid(ax_s, 'on');
hold(ax_s, 'off');

saveas(fig_snr_t, fullfile(out_dir, sprintf('SNR_ElapsedTime_MeanMinSNR_PerPtp_%ds.png', w_sec_traj)));

% --- Completion Bins (Q1..Qn): Passing Long Channels (%) ---
fig_p = figure('Name', 'Passing Long Channels by Completion Bin', 'Color', 'w', ...
    'Position', [110, 100, 1200, 720]);
imagesc(1:n_time_bins, 1:n_ptps, pass_mat, [0, 100]);
colormap(gca, cmap_ryg);
cb_p = colorbar;
cb_p.Label.String = 'Passing Long Channels (%)  [Red = Worse]';
cb_p.Label.FontSize = 11;

xticks(1:n_time_bins);
xticklabels(bin_labels);
yticks(1:n_ptps);
yticklabels(y_labels_sorted);
set(gca, 'FontSize', 7);
xlabel('Task Completion Bin');
ylabel('Participant ID');
title(sprintf('Passing Long Channels (%%) by Completion Bin (%ds Windows)', w_sec_traj));

saveas(fig_p, fullfile(out_dir, sprintf('SNR_CompletionBins_%dbins_%ds.png', n_time_bins, w_sec_traj)));

% --- Completion Bins (Q1..Qn): Mean Min-SNR ---
fig_snr_p = figure('Name', 'Mean Min-SNR by Completion Bin', 'Color', 'w', ...
    'Position', [120, 110, 1200, 720]);
ax_cp = axes(fig_snr_p);
imagesc(ax_cp, 1:n_time_bins, 1:n_ptps, snr_mat);
colormap(ax_cp, cmap_ryg);

all_snr_bin = snr_mat(~isnan(snr_mat));
if ~isempty(all_snr_bin)
    clim(ax_cp, [min(snr_threshold, prctile(all_snr_bin, 5)), ...
                 max(snr_threshold + 1, prctile(all_snr_bin, 95))]);
end

cb_cp = colorbar(ax_cp);
cb_cp.Label.String = 'Mean Min-SNR Across Long Channels  [Red = Lower SNR]';
cb_cp.Label.FontSize = 11;

xticks(ax_cp, 1:n_time_bins);
xticklabels(ax_cp, bin_labels);
yticks(ax_cp, 1:n_ptps);
yticklabels(ax_cp, y_labels_sorted);
set(ax_cp, 'FontSize', 7);
xlabel(ax_cp, 'Task Completion Bin');
ylabel(ax_cp, 'Participant ID');
title(ax_cp, sprintf('Mean Min-SNR by Completion Bin (%ds Windows)', w_sec_traj));

saveas(fig_snr_p, fullfile(out_dir, sprintf('SNR_CompletionBins_MeanMinSNR_%dbins_%ds.png', n_time_bins, w_sec_traj)));

fprintf('Saved all updated over-time quality figures to %s\n', out_dir);

%% 5e. Two-Time-Scale Participant Rows (Elapsed Time vs. Normalized Completion %)
fprintf('\n--- Plotting Elapsed Time & Normalized Completion %% Quality Views ---\n');

% Ensure n_time_bins is set (e.g., 4, 8, or 16)
if ~exist('n_time_bins', 'var') || isempty(n_time_bins)
    n_time_bins = 8;
end

% Red -> Yellow -> Green colormap (red = lower quality, green = higher quality)
n_c = 256;
half_c = floor(n_c / 2);
cmap_ryg = [ ...
    [linspace(0.85, 0.98, half_c)', linspace(0.22, 0.88, half_c)', linspace(0.20, 0.30, half_c)']; ...
    [linspace(0.98, 0.16, n_c - half_c)', linspace(0.88, 0.68, n_c - half_c)', linspace(0.30, 0.34, n_c - half_c)'] ...
];

% Sort participants by numeric Participant_ID ascending (1 at top)
ptp_labels = arrayfun(@(x) strtrim(raw(x).demographics('Subject')), 1:n_ptps, 'UniformOutput', false);
ptp_num_key = nan(n_ptps, 1);
for i = 1:n_ptps
    pid = raw(i).demographics('participant_id');
    if isempty(pid) || ~isnumeric(pid) || isnan(pid)
        tok = regexp(ptp_labels{i}, 'P(?<num>\d+(\.\d+)?)', 'names');
        if ~isempty(tok)
            pid = str2double(tok.num);
        else
            pid = NaN;
        end
    end
    ptp_num_key(i) = pid;
end
[~, sort_idx] = sort(ptp_num_key, 'ascend', 'MissingPlacement', 'last');
y_labels_sorted = strrep(ptp_labels(sort_idx), '_', '\_');

% --- View 1a: Participant Rows Over Elapsed Active Seconds (LongChan_PassPct, 0-100%) ---
fig_t = figure('Name', 'SNR Pass % Over Elapsed Time (Per Ptp)', 'Color', 'w', ...
    'Position', [90, 80, 1250, 720]);
ax1 = axes(fig_t);
colormap(ax1, cmap_ryg);
clim(ax1, [0, 100]);
hold(ax1, 'on');

max_sec = 0;
for r_pos = 1:n_ptps
    orig_i = sort_idx(r_pos);
    s_id = ptp_labels{orig_i};
    sub_rows = traj_tbl(strcmp(traj_tbl.Subject, s_id), :);
    if isempty(sub_rows), continue; end

    t_sec = sub_rows.Elapsed_Min * 60;
    pass_vals = sub_rows.LongChan_PassPct;
    max_sec = max(max_sec, max(t_sec, [], 'omitnan'));

    valid_w = ~isnan(t_sec) & ~isnan(pass_vals);
    if any(valid_w)
        v_t = t_sec(valid_w);
        v_p = max(0, min(100, pass_vals(valid_w)));
        c_idx = round((v_p / 100) * (n_c - 1)) + 1;
        m_colors = cmap_ryg(c_idx, :);
        scatter(ax1, v_t, repmat(r_pos, size(v_t)), 28, m_colors, 's', 'filled', ...
            'MarkerEdgeColor', 'none');
    end

    % Optional: mark active event/trial starts ('x') relative to task start
    stims = raw(orig_i).stimulus;
    ckeys = stims.keys;
    all_onsets = [];
    for k_c = 1:length(ckeys)
        st_obj = stims(ckeys{k_c});
        if ~isempty(st_obj.onset)
            all_onsets = [all_onsets; st_obj.onset(:)]; %#ok<AGROW>
        end
    end
    if ~isempty(all_onsets)
        rel_onsets = sort(all_onsets) - min(all_onsets);
        plot(ax1, rel_onsets, repmat(r_pos, size(rel_onsets)), 'x', ...
            'Color', [0.15 0.15 0.15], 'MarkerSize', 4, 'LineWidth', 0.8);
    end
end

set(ax1, 'YDir', 'reverse');
yticks(ax1, 1:n_ptps);
yticklabels(ax1, y_labels_sorted);
set(ax1, 'FontSize', 7);
xlim(ax1, [0, max(max_sec, 1)]);
ylim(ax1, [0.5, n_ptps + 0.5]);
xlabel(ax1, 'Elapsed Active Time (Seconds from Task Start)');
ylabel(ax1, 'Participant ID (1 at Top)');
title(ax1, sprintf('Long-Channel Pass %% Over Elapsed Time (%ds Windows, Red = 0%%, Green = 100%%, x = Event Onsets)', w_sec_traj));
cb_t = colorbar(ax1);
cb_t.Label.String = 'Long-Channel Pass % (SNR >= 6.67)';
grid(ax1, 'on');
hold(ax1, 'off');

saveas(fig_t, fullfile(out_dir, sprintf('SNR_ElapsedTime_PassPct_PerPtp_%ds.png', w_sec_traj)));

% --- View 1b: Companion Elapsed-Time View for Mean_Min_SNR ---
fig_snr_t = figure('Name', 'Mean Min-SNR Over Elapsed Time (Per Ptp)', 'Color', 'w', ...
    'Position', [100, 90, 1250, 720]);
ax_s = axes(fig_snr_t);
colormap(ax_s, cmap_ryg);

% Scale SNR from threshold (6.67) up to 95th percentile (or max) so low SNR is red
all_snr_vals = traj_tbl.Mean_Min_SNR(~isnan(traj_tbl.Mean_Min_SNR));
if isempty(all_snr_vals)
    snr_clim = [0, 20];
else
    snr_low  = min(snr_threshold, prctile(all_snr_vals, 5));
    snr_high = max(snr_threshold + 1, prctile(all_snr_vals, 95));
    snr_clim = [snr_low, snr_high];
end
clim(ax_s, snr_clim);
hold(ax_s, 'on');

for r_pos = 1:n_ptps
    orig_i = sort_idx(r_pos);
    s_id = ptp_labels{orig_i};
    sub_rows = traj_tbl(strcmp(traj_tbl.Subject, s_id), :);
    if isempty(sub_rows), continue; end

    t_sec = sub_rows.Elapsed_Min * 60;
    snr_vals = sub_rows.Mean_Min_SNR;
    valid_w = ~isnan(t_sec) & ~isnan(snr_vals);
    if any(valid_w)
        v_t = t_sec(valid_w);
        v_s = sub_rows.Mean_Min_SNR(valid_w);
        norm_s = max(0, min(1, (v_s - snr_clim(1)) / max(snr_clim(2) - snr_clim(1), eps)));
        c_idx = round(norm_s * (n_c - 1)) + 1;
        scatter(ax_s, v_t, repmat(r_pos, size(v_t)), 28, cmap_ryg(c_idx, :), 's', 'filled', ...
            'MarkerEdgeColor', 'none');
    end
end

set(ax_s, 'YDir', 'reverse');
yticks(ax_s, 1:n_ptps);
yticklabels(ax_s, y_labels_sorted);
set(ax_s, 'FontSize', 7);
xlim(ax_s, [0, max(max_sec, 1)]);
ylim(ax_s, [0.5, n_ptps + 0.5]);
xlabel(ax_s, 'Elapsed Active Time (Seconds from Task Start)');
ylabel(ax_s, 'Participant ID (1 at Top)');
title(ax_s, sprintf('Mean Min-SNR Over Elapsed Time (%ds Windows, Red = Lower SNR)', w_sec_traj));
cb_s = colorbar(ax_s);
cb_s.Label.String = 'Mean Min-SNR Across Long Channels';
grid(ax_s, 'on');
hold(ax_s, 'off');

saveas(fig_snr_t, fullfile(out_dir, sprintf('SNR_ElapsedTime_MeanMinSNR_PerPtp_%ds.png', w_sec_traj)));

% --- View 2: Participant Rows Over Normalized Completion % (N Bins) ---
comp_mat = nan(n_ptps, n_time_bins);
b_edges = linspace(0, 1, n_time_bins + 1);
for r_pos = 1:n_ptps
    orig_i = sort_idx(r_pos);
    s_id = ptp_labels{orig_i};
    sub_rows = traj_tbl(strcmp(traj_tbl.Subject, s_id), :);
    if isempty(sub_rows), continue; end

    for b = 1:n_time_bins
        if b < n_time_bins
            m_b = (sub_rows.Norm_Progress >= b_edges(b)) & (sub_rows.Norm_Progress < b_edges(b+1));
        else
            m_b = (sub_rows.Norm_Progress >= b_edges(b)) & (sub_rows.Norm_Progress <= b_edges(b+1));
        end
        if any(m_b)
            comp_mat(r_pos, b) = mean(sub_rows.LongChan_PassPct(m_b), 'omitnan');
        end
    end
end

fig_p = figure('Name', 'SNR Quality Over Completion % (Per Ptp)', 'Color', 'w', ...
    'Position', [110, 100, 1200, 720]);
imagesc(1:n_time_bins, 1:n_ptps, comp_mat, [0, 100]);
colormap(gca, cmap_ryg);
cb_p = colorbar;
cb_p.Label.String = 'Long-Channel Pass % (SNR >= 6.67)';

bin_centers_pct = ((0.5:(n_time_bins - 0.5)) / n_time_bins) * 100;
if n_time_bins <= 8
    xticks(1:n_time_bins);
    xticklabels(arrayfun(@(p) sprintf('%.0f%%', p), bin_centers_pct, 'UniformOutput', false));
else
    step_lbl = 2;
    idx_lbl = 1:step_lbl:n_time_bins;
    xticks(idx_lbl);
    xticklabels(arrayfun(@(p) sprintf('%.0f%%', p), bin_centers_pct(idx_lbl), 'UniformOutput', false));
end

yticks(1:n_ptps);
yticklabels(y_labels_sorted);
set(gca, 'FontSize', 7);
xlabel(sprintf('Task Completion Progress (%d Equal Bins, 0%% -> 100%%)', n_time_bins));
ylabel('Participant ID (1 at Top)');
title(sprintf('Long-Channel Pass %% by Completion Progress (%ds Windows, Red = Worse)', w_sec_traj));

saveas(fig_p, fullfile(out_dir, sprintf('SNR_CompletionPct_%dbins_%ds.png', n_time_bins, w_sec_traj)));

%% 6. Build & Export Benchmark CSVs
out_dir = 'D:\GitHub\Mars_fNIRS\Output\Experiments\SlidingWindow_SNR';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% --- Export 1: High-Level Comparison Summary CSV ---
method_names = [{'Static_ActiveTask'}, arrayfun(@(x) sprintf('Win_%ds', x), window_sizes_sec, 'UniformOutput', false)];
n_methods = length(method_names);

summary_tbl = table();
summary_tbl.Method                 = method_names';
summary_tbl.Window_Sec             = [NaN; window_sizes_sec(:)];
summary_tbl.Total_Long_Channels    = repmat(sum(total_long_per_ptp), n_methods, 1);
summary_tbl.Surviving_Channels     = sum(surviving_counts, 1)';
summary_tbl.Survival_Pct           = (summary_tbl.Surviving_Channels ./ summary_tbl.Total_Long_Channels) * 100;
summary_tbl.Pruned_Channels        = summary_tbl.Total_Long_Channels - summary_tbl.Surviving_Channels;
summary_tbl.Pruned_Pct             = (summary_tbl.Pruned_Channels ./ summary_tbl.Total_Long_Channels) * 100;
summary_tbl.Mean_Surviving_Per_Ptp = mean(surviving_counts, 1)';
summary_tbl.SD_Surviving_Per_Ptp   = std(surviving_counts, 0, 1)';
summary_tbl.Median_Surviving_Ptp   = median(surviving_counts, 1)';
summary_tbl.Min_Surviving_Ptp      = min(surviving_counts, [], 1)';
summary_tbl.Max_Surviving_Ptp      = max(surviving_counts, [], 1)';
summary_tbl.Ptps_Zero_Channels     = sum(surviving_counts == 0, 1)';

summary_csv = fullfile(out_dir, 'SlidingWindow_SNR_Summary.csv');
writetable(summary_tbl, summary_csv);

% --- Export 2: Granular Channel x Participant Survival Matrix CSV ---
keep_headers = arrayfun(@(x) sprintf('Win_%ds_Keep', x), window_sizes_sec, 'UniformOutput', false);
fail_headers = arrayfun(@(x) sprintf('Win_%ds_FailPct', x), window_sizes_sec, 'UniformOutput', false);
all_headers  = [{'Subject', 'Participant_ID', 'Source', 'Detector', 'Channel_Label', 'Static_Keep', 'Static_Min_SNR'}, ...
                keep_headers, fail_headers];

chan_tbl = cell2table(chan_rows, 'VariableNames', all_headers);
chan_csv = fullfile(out_dir, 'SlidingWindow_SNR_ChannelMatrix.csv');
writetable(chan_tbl, chan_csv);

%% 7. Print Comparison Table to Command Window
fprintf('\n=== SLIDING-WINDOW SNR BENCHMARK SUMMARY (SNR >= 6.67 | Prune if > 50%% Windows Fail) ===\n');
disp(summary_tbl);
fprintf('Saved Summary CSV:        %s\n', summary_csv);
fprintf('Saved Channel Matrix CSV: %s\n', chan_csv);

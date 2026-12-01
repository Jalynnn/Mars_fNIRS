% FirstLevel.m
% Jalynn Nicoly September 29th, 2026
% This is script 2/4 with a focus on analyzing individuals ptps
% Input: Output from preprocess.m; raw objects; bad channels from
% preprocess.m from saved csv
% Task: Running continuous GLM
% Output: Array of ChannelStats / SubjStats with Beta and HbO/HbR

%% Section A

% The purpose of this section is to setup MATLAB paths in case Preprocess.m
% is not run prior to FirstLevel.m

% Command Window Update
fprintf('--- Starting fNIRS FirstLevel.m ---\n')

% Clear Terminal
clear, clc

% Silence naming conflict warnings
warning('off', 'MATLAB:dispatcher:nameConflict');

%% 1. Set MATLAB Paths

% Add NIRS Toolbox to MATLAB Path
% addpath(genpath('C:\Users\Jalynn\Documents\GitHub\nirs-toolbox')) % Laptop
addpath(genpath('D:\GitHub\nirs-toolbox')) % PC

% Add NIRS SPM 
% addpath('C:\Users\Jalynn\Documents\GitHub\spm12') % Laptop
addpath('D:\GitHub\spm12') % PC

% https://www.nitrc.org/projects/nirs_spm/
% addpath('C:\Users\Jalynn\Downloads\NIRS_SPM_v4_r1') % Laptop
addpath('D:\GitHub\NIRS_SPM_v4_r1') % PC

%% 2. Load Preprocessed Cohort Data & Prune Execution/Debrief

% This section covers the complete and first instance only loading of data

%% 2a. Load Complete Preprocessed Cohort Data & Prune Execution/Debrief

% Command Window Update
fprintf('\n--- Loading Preprocessed Cohort Data ---\n')

% Preprocess.m saved to Derivatives folder with following file name
% derivatives_dir = "C:\Users\Jalynn\Documents\GitHub\Mars_fNIRS\Output\Preprocess"; % Laptop
derivatives_dir = 'D:\GitHub\Mars_fNIRS\Output\Preprocess'; % PC
load_file = fullfile(derivatives_dir, "Hb_preprocessed_cohort.mat");

% Error checking if file exists yet
if ~exist(load_file, 'file')
    error('Please run Preprocess.m first.');
end

% Command window update
fprintf('Loading: %s ...\n', load_file);

% Load preprocessed data and QA table
loaded_data = load(load_file, 'Hb', 'qa_table');

% Assign columns to variables
Hb = loaded_data.Hb;
qa_table = loaded_data.qa_table;

% Collect the length of Hb - The num of ptps
num_ptps = length(Hb);

% Command window update
fprintf('Successfully loaded %d participant recordings.\n', num_ptps);

% Verification check ran in command window with export saved in
% FirstLevelOutput folder

% Command window update
fprintf('\n--- Pruning Unwanted Conditions Across Cohort ---\n');

% Confirm with Cara --> confirmed
% My understanding is we removed both execution and debrief
conditions_to_prune = {'execution', 'debrief'};

% Set default to 0
total_pruned = 0;

% For each ptp / recall saved in Hb instead of raw_clean
for i = 1:length(Hb)
    % Collect key
    st_keys = Hb(i).stimulus.keys;
    % for each condition/stimulus found
    for c = 1:length(conditions_to_prune)
        % collect the name of current condition
        cond_name = conditions_to_prune{c};
        
        % if it matches pruned conditions...
        if Hb(i).stimulus.iskey(cond_name)
            % Remove the condition/event/merged,at,etc.
            Hb(i).stimulus = Hb(i).stimulus.remove(cond_name);

            % Increase the count by 1
            total_pruned = total_pruned + 1;
        end
    end
end

% Command window update
fprintf('Successfully pruned %d condition instances across %d participants.\n', ...
    total_pruned, length(Hb));

%% 2b. Restrict Key Tasks to First Instance & Separate Subsequent Visits/Reports

% Command Window Prompt
fprintf('\n--- Restricting Analysis to First Instance & Isolating Subsequent Occurrences ---\n');

% Loop through each Hb item
for i = 1:length(Hb)

    % Extract the stimulus (recall nirs.design.StimulusEvents obj)
    st = Hb(i).stimulus;
    
    % First: Average all status check-ins that occur before 'enroute'
    % Original: Only first status check-in

    % In the updated version of status check-in, the goal is to average all
    % status check-ins prior to the first enroute onset.
    % There are a few edge cases:
    % 1. Cutoff time is the onset of enroute. If no enroute (like the last
    % pair), then use the entire duration.
    % 2. No check-ins before enroute. Just use the first status check-in no
    % matter where it is. However report it in command window
    % Due to this added command window desire, the following code is added:

    % Nov 18th 2026
    % Instead of using 'enroute' we are using 'at'
    % Plus this change is also being applied to both tricorder events

    % Extract participant ID for terminal window documentation
    if isprop(Hb(i), 'demographics') && Hb(i).demographics.iskey('participant_id')
        ptp_label = num2str(Hb(i).demographics('participant_id'));
    else
        ptp_label = sprintf('Index %d in Hb; Not same as ptp id', i);
    end

    % Add section to determine the cutoff

    % List of onset options
    at_keys = {'at_true_site', 'at_decoy_site'};
    % Empty array for onset options timing
    at_onsets = []; 
    % Loop through each site option
    for ak = 1:length(at_keys)
        if st.iskey(at_keys{ak}) && ~isempty(st(at_keys{ak}).onset)
            at_onsets(end+1) = st(at_keys{ak}).onset(1);
        end
    end

    % What if a pair/ptp never reaches enroute?
    if isempty(at_onsets)
        fprintf('Ptp %s never arrived at any site (no at_true_site/at_decoy_site); using full session duration.\n', ptp_label);
        t_cutoff = Inf;
    else
        % Else just take the soonest onset
        t_cutoff = min(at_onsets);
    end

    % Keep all status check-ins that occur before first enroute/at
    if st.iskey('status_check')

        % Retrieve the status check obj with onset,dur,etc.
        sc = st('status_check');

        % If there is more than one instance (varies by ptp)
        % if length(sc.onset) > 1 % Not yet - Now we look at onset
        if ~isempty(sc.onset)

            % Now we need to determine if the onset occurs before the
            % cutoff of enroute/at
            keep_idx = find(sc.onset < t_cutoff);
            % If it occurs after the cutoff:
            sub_idx = find(sc.onset >= t_cutoff);

            % Edge case: No check-ins before cutoff
            if isempty(keep_idx)
                fprintf('Ptp %s had 0 check-ins before enroute/at. Using first status check-in anyway.', ptp_label);
                keep_idx = 1;
                % remaining if any goes to sub / after cutoff
                sub_idx = 2:length(sc.onset);
            end

            % If there are any remaining status check-ins:
            if ~isempty(sub_idx)

                % Create nuisance object for subsequent check-ins (index 2:end)
                % New stimulus event
                sc_sub = nirs.design.StimulusEvents();
    
                % New column in GLM design matrix for unrelated check in events
                sc_sub.name = 'status_check_subsequent';
    
                % extract all elements for onset except the first one
                sc_sub.onset = sc.onset(sub_idx);
    
                % extract all elements for dur except the first one
                sc_sub.dur = sc.dur(sub_idx);
    
                % Create new size
                sc_sub.amp = ones(size(sc_sub.onset));
    
                % Assign to new dictionary 
                Hb(i).stimulus('status_check_subsequent') = sc_sub;
            end
            
            % Restrict primary regressor strictly to the first instance for
            % onset, dur, amp, and dictionary obj
            sc.onset = sc.onset(keep_idx);
            sc.dur = sc.dur(keep_idx);
            % since there might be more than 1 check-in, we can't just say
            % 1.0
            sc.amp = ones(size(sc.onset));
            Hb(i).stimulus('status_check') = sc;
        end
    end

    % Second: Only First Tricorder Switch
    % Ok but now separated into true and decoy
    tri_keys = {'tricorder_switch_true', 'tricorder_switch_decoy'};
    
    % Second UPDATED: Actually avg tricorder switches up until 'at'

    % Needed to add a nested loop due to multiple keys
    for tk = 1:length(tri_keys)

        % Current key
        t_key = tri_keys{tk};
    
        % Similarly, separate the tricorder first instance from the rest
        if st.iskey(t_key)
    
            % Retrieve the tricorder obj with onset,dur,etc.
            ts = st(t_key);
    
            % If there is more than one instance (varies by ptp)
            % if length(ts.onset) > 1
            % Meh keep consistent with status check ins
            if ~isempty(ts.onset)

                keep_idx = find(ts.onset < t_cutoff);
                sub_idx = find(ts.onset >= t_cutoff);

                % Same as before - separate all components from the first
                % instance and the remaining
                % These are the remaining components
                % well not first component anymore; the first avgs
                if ~isempty(sub_idx)
                    ts_sub = nirs.design.StimulusEvents();
                    ts_sub.name = [t_key '_subsequent'];
                    % ts_sub.onset = ts.onset(2:end);
                    % ts_sub.dur = ts.dur(2:end);
                    ts_sub.onset = ts.onset(sub_idx);
                    ts_sub.dur = ts.dur(sub_idx);
                    ts_sub.amp = ones(size(ts_sub.onset));
                    Hb(i).stimulus([t_key '_subsequent']) = ts_sub;
                end
                
                % These are the first instances that are saved per participant
                % Keep only pre-arrival switches in the primary regressor; otherwise remove it
                if ~isempty(keep_idx)
                    ts.onset = ts.onset(keep_idx);
                    ts.dur = ts.dur(keep_idx);
                    ts.amp = ones(size(ts.onset));
                    Hb(i).stimulus(t_key) = ts;
                else
                    fprintf('Ptp %s had 0 %s events before first arrival (t < %.1fs); removing primary regressor.\n', ...
                        ptp_label, t_key, t_cutoff);
                    Hb(i).stimulus = Hb(i).stimulus.remove(t_key);
                end
            end
        end
    end

    % Third: First Arrival Site

    % This section was almost completely turned around so that second
    % destinations were no longer removed
    % This section needs to prep a total of five regressors for all three
    % types of contrasts: time, site, and time+site

    % Isolate First Visit to True & Decoy Sites (4 regressors) & Pool
    % Repeat Visits (+1 regressor)
    site_map = { ...
        'enroute_true_site',  'enroute_true_site_1st'; ...
        'at_true_site',       'at_true_site_1st'; ...
        'enroute_decoy_site', 'enroute_decoy_site_1st'; ...
        'at_decoy_site',      'at_decoy_site_1st' ...
    };
    repeat_onsets = [];
    repeat_durs   = [];
    
    % Determine which site was arrived to first
    % We care about 'at' not 'enroute' here
    % Modified to include incomplete enroute visits
    has_true = st.iskey('at_true_site') && ~isempty(st('at_true_site').onset);
    has_decoy = st.iskey('at_decoy_site') && ~isempty(st('at_decoy_site').onset);
    
    % If the pair arrived at two destinations
    % if has_true && has_decoy
    % Issue with &&!! At least one pair was at true then enroute to decoy
    % but never got to decoy; so the enroute decoy wasn't being added to
    % the second destination
    % Sooo instead of every dyad that has visited both enter the if
    % statement
    % Every dyad that has visited at least one enters...
    % if has_true || has_decoy

        % Does that make sense?
        % Previously, this section needed both 'at' sites to set up second
        % dest
        % but now, it uses 'enroute' for second dest too

        % Why do this? 
        % Enroute decoy site would get included in the first destination if
        % not categorized as second
        % This is not an issue in merged pipeline since enroute and at are
        % merged!

        % Extract the onset of both visits
        % (1) pulls the first onset, no matter how many times they visited
        % either
        % t_true = st('at_true_site').onset(1);
        % t_decoy = st('at_decoy_site').onset(1);
        % Modified here as well because now it checks IF the dyad did start
        % to enter both sites
        % Now it just sets the other arrival to Inf so the first arrival is
        % always less than
        % if has_true,  t_true  = st('at_true_site').onset(1);  else, t_true  = Inf; end
        % if has_decoy, t_decoy = st('at_decoy_site').onset(1); else, t_decoy = Inf; end
        
        % Determine which one came first
        % if t_true < t_decoy
        %     % Correct site was visited first! Decoy site is the second destination
        %     second_dest_blocks = {'at_decoy_site', 'enroute_decoy_site'};
        % else
        %     % Decoy site was visited first! True site is the second destination
        %     second_dest_blocks = {'at_true_site', 'enroute_true_site'};
        % end
        
        % Pool second destination blocks into a nuisance regressor
        % Similar to tricorder, separate the first and remaining sites
        % arrived at

        % Creating a new instance so new arrays
        % sec_onsets = [];
        % sec_durs = [];

    % Loops through site maps instead
    for sm = 1:size(site_map, 1)

        raw_key = site_map{sm, 1};
        new_key = site_map{sm, 2};

        % Loop through number of remaining arrivals
        % for b = 1:length(second_dest_blocks)

            % Extract the name of second destination
            % b_name = second_dest_blocks{b};
        
        % If that name/event is in the stimulus dictionary
        if st.iskey(raw_key)

            % Retrieve stimulus block
            ev = st(raw_key);

            Hb(i).stimulus = Hb(i).stimulus.remove(raw_key);

            % % If that name/event is in the stimulus dictionary
            % if st.iskey(b_name)
            % 
            %     % Retrieve stimulus block
            %     b_stim = st(b_name);

                % Retreive onset and dur
                % sec_onsets = [sec_onsets; b_stim.onset(:)];
                % sec_durs = [sec_durs;   b_stim.dur(:)];

                % Remove from primary task set
                % Hb(i).stimulus = Hb(i).stimulus.remove(b_name);
            % end
                
            % Creates the combined nuisance regressor here
            % Saves the second destination events in a new column in GLM matrix
            % if ~isempty(sec_onsets)
            if ~isempty(ev.onset)
    
                % Route any 2nd+ visit to the exact same site into repeat nuisance pool
                if length(ev.onset) > 1
                    repeat_onsets = [repeat_onsets; ev.onset(2:end)];
                    repeat_durs   = [repeat_durs;   ev.dur(2:end)];
                end
    
                % % Takes a subset of onsets and durs
                % [sec_onsets, s_idx] = sort(sec_onsets);
                % sec_durs = sec_durs(s_idx);
                
                % % Creates new stimulusEvents obj with sub components
                % sec_stim = nirs.design.StimulusEvents();
                % sec_stim.name = 'site_second_destination';
                % sec_stim.onset = sec_onsets;
                % sec_stim.dur = sec_durs;
                % sec_stim.amp = ones(size(sec_onsets));
                % Hb(i).stimulus('site_second_destination') = sec_stim;
    
                ev_1st = nirs.design.StimulusEvents();
                ev_1st.name = new_key;
                ev_1st.onset = ev.onset(1);
                ev_1st.dur = ev.dur(1);
                ev_1st.amp = 1;
                Hb(i).stimulus(new_key) = ev_1st;
            end
        end
    end

    if ~isempty(repeat_onsets)
        [repeat_onsets, sort_r] = sort(repeat_onsets);
        repeat_durs             = repeat_durs(sort_r);
        rep_ev                  = nirs.design.StimulusEvents();
        rep_ev.name             = 'site_repeat_subsequent';
        rep_ev.onset            = repeat_onsets;
        rep_ev.dur              = repeat_durs;
        rep_ev.amp              = ones(size(repeat_onsets));
        Hb(i).stimulus('site_repeat_subsequent') = rep_ev;
    end
end

% Command window print line
fprintf('Stimulus arrays updated: First instances preserved, subsequent occurrences routed to nuisance regressors.\n');

%% Section B

% The focus of this section is on stimulus basis configuration for
% individual and team levels along with dual model branching since we are
% using both HRF and FIR (We progress with only HRF)

% Command Window Update
fprintf('--- Configure Dual-Branch (HRF & FIR) GLM Basis Functions ---\n')

%% 3. Dual Model Framework Definitions

% There are two frameworks we are running with. HRF and FIR

% Start with stimulus classification into blocks vs events vs baselines
% There were 19 extracted stimulus keys found in FirstLevelOutput

% Sustained Task Blocks -> Convolved with Canonical HRF
% (Contains the 4 core mission phases + overall execution parent block)
block_conditions = { ...
    'planning_individual', ... % Planning
    'planning_team', ... % Planning
    'enroute_true_site_1st', ... % Execution
    'enroute_decoy_site_1st', ... % Execution
    'at_true_site_1st', ... % Execution
    'at_decoy_site_1st', ... % Execution
    % 'execution' ... % EXCLUDED
};

% Transient Task Events -> Convolved with Canonical HRF + Temporal Derivative
% (The 5 discrete cognitive events/actions)
event_conditions = { ...
    'certainty_individual', ... % Planning
    'certainty_consensus', ... % Planning
    'spam_pop_up', ... % Execution
    'tricorder_switch_true', ... % Execution
    'tricorder_switch_decoy', ... % Execution
    'status_check' ... % Execution
};

% Matched Baselines, Fixations & Nuisance Windows -> Canonical HRF
baseline_conditions = { ...
    'fixation_baseline_start', ...
    'fixation_baseline_end', ...
    'planning_baseline', ...
    'null_block', ...
    'null_event', ...
    'null_event_prespam', ... % 'debrief' ... % EXCLUDED
    'status_check_subsequent', ... % Nuisance
    'tricorder_switch_true_subsequent', ... % Nuisance
    'tricorder_switch_decoy_subsequent', ... % Nuisance
    'site_repeat_subsequent' ... % Nuisance 2nd visit to same sites
};

% Since we are no longer using the 'execution' and 'debrief' blocks, also
% necessary to remove them from the ptps which is done in step 2

%% 3a. Branch 1: HRF

job_hrf = nirs.modules.AddAuxRegressors();
job_hrf = nirs.modules.GLM(job_hrf);
job_hrf.name = 'HRF GLM';
job_hrf.type = 'AR-IRLS';

% Blocks and baselines get default canonical w/o derivative
job_hrf.basis('default') = nirs.design.basis.Canonical();

% Define canonical w/ temporal derivative for events
basis_with_deriv = nirs.design.basis.Canonical();
% Adds derivative
basis_with_deriv.incDeriv = true;
% Keep false to drop derivative betas
basis_with_deriv.keepDerivs = false;

% Assign Canonical + Temporal Derivative to transient events
% event_conditions refers to the structs above
for k = 1:length(event_conditions)
    % for one of the events in that struct
    c_name = event_conditions{k};
    
    % Transients use canonical and temporal derivative
    job_hrf.basis(c_name) = basis_with_deriv;
end

% Command window update
fprintf('Branch 1 (HRF): Canonical HRF assigned to blocks/baselines; Canonical+Deriv assigned to %d events.\n', ...
    length(event_conditions));

%% 3b. Branch 2: FIR

job_fir = nirs.modules.GLM();
job_fir.name = 'FIR GLM';
job_fir.type = 'AR-IRLS';

% A little more effort goes into create fir basis
% Instantiate the FIR basis object for impulse deconvolution
fir_obj = nirs.design.basis.FIR();

% Design decisions based on paper Section 3.2.4
% https://pmc.ncbi.nlm.nih.gov/articles/PMC11218834/
% mean duration + 12 to 18
fir_obj.nbins = 23; % 23 1-second bins ([0 to 22s] post-stimulus window)
% To match Fs
fir_obj.binwidth = 1.0; % Matches 1.0 Hz sampling rate (Fs = 1.0 Hz)
% The events are not identical lengths
fir_obj.isIRF = true; % Impulse response formulation for transient events

% Extract all unique stimulus events
all_stim_keys = {};

% Loop through each Hb
for i = 1:length(Hb)

    % Extract the currently available event
    k_i = Hb(i).stimulus.keys;

    % Add to the list
    all_stim_keys = [all_stim_keys; k_i(:)];
end

% Array of all available stimulus events
all_stim_keys = unique(all_stim_keys);

% Dictionary mapping
canonical_obj = nirs.design.basis.Canonical();
fir_dict = Dictionary();
fir_dict('default') = canonical_obj;

for i = 1:length(all_stim_keys)
    fir_dict(all_stim_keys{i}) = canonical_obj;
end

% Restrict 23-bin FIR deconvolution ONLY to transient impulse events - help
% reduce ranking issues
% No tricorder switch or certainty individual - confirm why
% We end up not using FIR at all so I'm not too worried about this section
primary_fir_events = {'spam_pop_up', 'null_event_prespam'};

% For each of the transient events
for k = 1:length(primary_fir_events)
    if ismember(primary_fir_events{k}, all_stim_keys)
        fir_dict(primary_fir_events{k}) = fir_obj;
        fprintf('  FIR active on condition: %s (23 bins)\n', primary_fir_events{k});
    end
end

job_fir.basis = fir_dict;

% Command window updates
fprintf('Branch 2 (FIR): Configured targeted FIR on primary impulse events with Canonical blocks.\n');
fprintf('--- Section B Setup Complete ---\n\n');

%% 4. Experimental Design Matrix Architecture

% Verifies that all modeled task blocks, events, and baselines are present
% Checks for condition presence across ptps

all_modeled_conditions = [block_conditions, event_conditions, baseline_conditions];

% Command window updates
fprintf('[Step 4] Configured %d total design matrix regressors:\n', length(all_modeled_conditions));
fprintf('   - %d Sustained Task Blocks (Canonical HRF)\n', length(block_conditions));
fprintf('   - %d Transient Events (Canonical HRF + Temporal Derivative)\n', length(event_conditions));
fprintf('   - %d Matched Baselines, Fixations & Nuisance Windows (Canonical HRF)\n', length(baseline_conditions));

% Optional sanity check: verify design matrix column construction on Hb(1)
try
    sample_dm = job_hrf.create_design_matrix(Hb(1));
    fprintf('   - Hb(1) Design Matrix generated successfully (%d timepoints x %d regressors).\n', ...
        size(sample_dm, 1), size(sample_dm, 2));
catch
    % Handled cleanly if create_design_matrix syntax varies by toolbox release
    fprintf('   - Design matrix architecture registered in job_hrf/job_fir basis dictionaries.\n');
end

%% 5. Short-Separation Physiological Nuisance Regression

% Append SSCs as systemic regressors
% Done by setting the following as true
% Seeking for distances < 15 mm - confirmed to be only the true 8

job_hrf.AddShortSepRegressors = true;
job_fir.AddShortSepRegressors = true;

% Verify short-channel detection on first participant
if ismember('ShortSeperation', Hb(1).probe.link.Properties.VariableNames)
    n_ssc = sum(Hb(1).probe.link.ShortSeperation);
else
    n_ssc = sum(Hb(1).probe.distances < 15);
end

fprintf('[Step 5] Short-separation physiological nuisance regression enabled on both branches.\n');
fprintf('   - Detected %d short-separation channels (HbO & HbR) (%d physical optode pairs) in probe geometry.\n', ...
    n_ssc, n_ssc / 2);
fprintf('--- Section B Setup Complete (Steps 3, 4, and 5) ---\n\n');

%% Section C. First-Level Statistical Estimation (AR-IRLS)

% Pre-GLM Correction: Resolve Temporal Collinearity for Sub-Second Collisions
% At Fs = 1.0 Hz, events within <1.0s collapse into the same discrete time bin.
% If tricorder_switch and spam_pop_up occur concurrently, convolving them produces
% identical regressor columns (r = 1.0), triggering a checkRank failure.
% Apply a minimal +1.0s jitter to tricorder_switch when a collision (<1.0s) occurs.

% With the tricorder split, I'm not sure if the ptp 46? had correct or
% decoy tricorder so it loops through both 

% Command window prompt
fprintf('\n--- Evaluating Event Timing Separation Across Cohort ---\n');

% Loop through each Hb item
for i = 1:length(Hb)

    % Extract stimulus event name
    st = Hb(i).stimulus;

    % If stimulus is spam or tricorder
    % this section is really specific to ptp 46 since it had the same onset
    % time
    if st.iskey('spam_pop_up') % && st.iskey('tricorder_switch')

        % Collect the onset for both
        s_on = st('spam_pop_up').onset;
        % t_on = st('tricorder_switch').onset;

        % Added for split tricorder
        for tk = {'tricorder_switch_true', 'tricorder_switch_decoy'}
            t_key = tk{1};
            if st.iskey(t_key)
                t_on = st(t_key).onset;
        
                % If both are available
                if ~isempty(s_on) && ~isempty(t_on)
        
                    % Take the absolute time of each event
                    % Take the minimum difference
                    dt_matrix = abs(s_on(:) - t_on(:)');
                    min_dt = min(dt_matrix(:));
                    
                    % if it's less than one
                    % as in, if it occurred in the same second..
                    if min_dt < 1.0
        
                        % Command window update
                        fprintf('  Adjusting Participant %02d (%s): min delta = %.2fs (<1.0s threshold).\n', i, t_key, min_dt);
        
                        % Take the tricorder event
                        % tri_stim = st('tricorder_switch');
                        tri_stim = st(t_key);
        
                        % And update it's onset time by +1 sec
                        tri_stim.onset = tri_stim.onset + 1.0;
        
                        % Save the stimulusEvent
                        % Hb(i).stimulus('tricorder_switch') = tri_stim;
                        Hb(i).stimulus(t_key) = tri_stim;
        
                        % Command window update
                        fprintf('  -> Shifted tricorder by +1.0s to break discrete bin collision.\n');
                    end
                end
            end
        end
    end
end

% Collect num of ptps
num_ptps = length(Hb);

% Initialize Parallel Pool if available on the machine
% Why? First Level takes forever
if isempty(gcp('nocreate'))
    try
        parpool('Processes');
    catch
        fprintf('Running on single process (no parallel pool available).\n');
    end
end

% %% 6a. Execute Branch 1 (Primary Model: Mixed Block/Event Canonical HRF)
% 
% % Command window updates
% fprintf('\n--- Running Branch 1: Mixed Block/Event Canonical HRF GLM ---\n');
% fprintf('Fitting %d participants with AR-IRLS...\n', num_ptps);
% 
% % Starts a timer because I'm curious how long FirstLevel takes
% % For my setup, HRF and FIR together was about an hour
% t_hrf_start = tic;
% 
% % Run the job object
% SubjStats_HRF = job_hrf.run(Hb);
% 
% % Collect the elapsed time using the start time
% t_hrf_elapsed = toc(t_hrf_start);
% 
% % Command window update on how long it took
% fprintf('Branch 1 complete: %d SubjStats generated in %.2f minutes (%.1f s/ptp).\n', ...
%     length(SubjStats_HRF), t_hrf_elapsed / 60, t_hrf_elapsed / num_ptps);
% 
% % Checkpoint Save: Guarantee Branch 1 is never lost
% % Even if FirstLevel quits early during FIR
% % save_dir = 'C:\Users\Jalynn\Documents\GitHub\Mars_fNIRS\Output\FirstLevel'; % Laptop
% save_dir = 'D:\GitHub\Mars_fNIRS\Output\FirstLevel'; % PC
% 
% % If directory doesn't exist, create it
% if ~exist(save_dir, 'dir'), mkdir(save_dir); end
% 
% % Command window update
% fprintf('Saving intermediate Branch 1 checkpoint...\n');
% 
% % Save checkpoint
% save(fullfile(save_dir, 'SubjStats_HRF_checkpoint.mat'), 'SubjStats_HRF', '-v7.3');

%% 6a. Execute Branch 1 (Primary Model: Mixed Block/Event Canonical HRF)
% Option 2: Separate null_block and null_event_prespam into parallel GLMs
% to eliminate 100% nesting collinearity.

fprintf('\n--- Preparing Decoupled Stimulus Sets (Option 2) ---\n');
Hb_main = Hb;
Hb_prespam = Hb;

for i = 1:num_ptps
    if Hb_main(i).stimulus.iskey('null_event_prespam')
        Hb_main(i).stimulus = Hb_main(i).stimulus.remove('null_event_prespam');
    end
    if Hb_prespam(i).stimulus.iskey('null_block')
        Hb_prespam(i).stimulus = Hb_prespam(i).stimulus.remove('null_block');
    end
end

fprintf('\n--- Running Branch 1A: Main HRF GLM (clean null_block) ---\n');
fprintf('Fitting %d participants with AR-IRLS...\n', num_ptps);
t_hrf_start = tic;
SubjStats_HRF = job_hrf.run(Hb_main);
t_hrf_elapsed = toc(t_hrf_start);
fprintf('Branch 1A complete in %.2f minutes (%.1f s/ptp).\n', ...
    t_hrf_elapsed / 60, t_hrf_elapsed / num_ptps);

fprintf('\n--- Running Branch 1B: Pre-Spam HRF GLM (clean null_event_prespam) ---\n');
t_pre_start = tic;
SubjStats_HRF_PreSpam = job_hrf.run(Hb_prespam);
t_pre_elapsed = toc(t_pre_start);
fprintf('Branch 1B complete in %.2f minutes (%.1f s/ptp).\n', ...
    t_pre_elapsed / 60, t_pre_elapsed / num_ptps);

save_dir = 'D:\GitHub\Mars_fNIRS\Output\FirstLevel'; % PC
if ~exist(save_dir, 'dir'), mkdir(save_dir); end

fprintf('Saving intermediate Branch 1 checkpoint...\n');
save(fullfile(save_dir, 'SubjStats_HRF_checkpoint.mat'), ...
    'SubjStats_HRF', 'SubjStats_HRF_PreSpam', '-v7.3');

%% 6b. Execute Branch 2 (Model Validation / Shape Evaluation: Targeted FIR)

% Decided to comment out FIR since it is not being used
% Keep empty
SubjStats_FIR = [];
% Command window updates
fprintf('\n--- Branch 2 (FIR GLM) skipped ---\n');

% % Command window updates
% fprintf('\n--- Running Branch 2: Finite Impulse Response (FIR) GLM ---\n');
% fprintf('Fitting targeted impulse deconvolution across %d participants...\n', num_ptps);
% 
% % Start timer
% t_fir_start = tic;
% 
% % Run job to preprocess with FIR
% SubjStats_FIR = job_fir.run(Hb);
% 
% % Calculate elapsed time since start
% t_fir_elapsed = toc(t_fir_start);
% 
% % Command window update on the length of time it took for FIR
% fprintf('Branch 2 complete: %d SubjStats generated in %.2f minutes (%.1f s/ptp).\n', ...
%     length(SubjStats_FIR), t_fir_elapsed / 60, t_fir_elapsed / num_ptps);

%% 6c. Section C Verification & Save Check

% Command window updates
% Added the check if empty since FIR is now commented out
fprintf('\n--- Section C Verification Check ---\n');
fprintf('SubjStats_HRF array size: [%s]\n', num2str(size(SubjStats_HRF)));
fprintf('HRF variables on SubjStats(1): %d beta rows estimated.\n', height(SubjStats_HRF(1).table));
if ~isempty(SubjStats_FIR)
    fprintf('SubjStats_FIR array size: [%s]\n', num2str(size(SubjStats_FIR)));
    fprintf('FIR variables on SubjStats(1): %d beta rows estimated.\n', height(SubjStats_FIR(1).table));
end
fprintf('--- Section C Execution Complete ---\n\n');

%% Section D: Baseline Contrast Subtraction & Parameter Selection

% Quote from Methods
% "Short-separation channel time-series were included as first-level
% nuisance regressors to additionally control for superficial systemic 
% artifacts."

% Quote from Methods
% "The activation signal for each of the channels over the session was 
% then fit to an individual design matrix for each participant, using 
% custom scripts calling the estimation functions from NIRS-ToolBox 
% (Ye et al., 2009)."

%% 7. Compute Baseline-Referenced Contrasts (Branch 1 HRF)

%% 7a. Define task-match baselines and all tasks (stimulusEvents)

task_matched_pairs = { ...
    'planning_individual', 'planning_baseline'; ...
    'planning_team', 'planning_baseline'; ...
    'enroute_true_site_sitelocked', 'null_block'; ...
    'at_true_site_sitelocked', 'null_block'; ...
    'enroute_decoy_site_sitelocked', 'null_block'; ...
    'at_decoy_site_sitelocked', 'null_block'; ...
    'enroute_first_site_timelocked', 'null_block'; ...
    'at_first_site_timelocked', 'null_block'; ...
    'spam_pop_up', 'null_event_prespam'; ...
    'status_check', 'null_event'; ...
    'tricorder_switch_true', 'null_event'; ...
    'tricorder_switch_decoy', 'null_event'; ...
    'certainty_individual','planning_baseline'; ...
    'certainty_consensus', 'planning_baseline'  ...
};

    % 'enroute_true_site', 'null_block'; ...
    % 'enroute_decoy_site', 'null_block'; ...
    % 'at_true_site', 'null_block'; ...
    % 'at_decoy_site', 'null_block'; ...

fixation_tasks = { ...
    'planning_individual', ...
    'planning_team', ...
    'enroute_true_site_sitelocked', ...
    'at_true_site_sitelocked', ...
    'enroute_decoy_site_sitelocked', ...
    'at_decoy_site_sitelocked', ...
    'enroute_first_site_timelocked', ...
    'at_first_site_timelocked', ...
    'spam_pop_up', ...
    'status_check', ...
    'tricorder_switch_true', ...
    'tricorder_switch_decoy', ...
    'certainty_individual', ...
    'certainty_consensus' ...
};

    % 'enroute_true_site', ...
    % 'enroute_decoy_site', ...
    % 'at_true_site', ...
    % 'at_decoy_site', ...

%% 7b. Computes first-level contrasts from fitted GLM

% Initializes three types of structs for all contrasts; for taskmatched;
% and fixations
Contrasts_HRF = struct();
Contrasts_HRF.TaskMatched = struct();
Contrasts_HRF.Fixation = struct();

% Extract num of ptps from HRF channelStats obj
num_ptps = length(SubjStats_HRF);

% For each of the task matched pairs
for p = 1:size(task_matched_pairs, 1)

    % .() creates a struct from a string var
    % repmat replicates an empty channelStats to avoid dynamic array
    % resizing inside of a loop
    Contrasts_HRF.TaskMatched.(task_matched_pairs{p, 1}) = repmat(nirs.core.ChannelStats, num_ptps, 1);

end

% For each of the fixation tasks
for t = 1:length(fixation_tasks)

    % .() creates a struct from a string var
    % repmat again replicates an empty channelStat
    Contrasts_HRF.Fixation.(fixation_tasks{t}) = repmat(nirs.core.ChannelStats, num_ptps, 1);

end

% Command window update
fprintf('Computing dual-baseline contrasts across %d participants...\n', num_ptps);

% Start timer again for curiosity sake
t_contrast_start = tic;

% Loop through each participant
for i = 1:num_ptps

    % Extract the i-th ptp GLM results
    stats_i = SubjStats_HRF(i);

    % Extract name of conditions/events available
    cond_names = stats_i.conditions;

    % Added to pull the onsets of each of the '1st' site visits
    % 1st as in 1st visit to true/decoy, not that they are the 1st
    % If it doesn't exist - Onset is Inf; for ptps that didn't visit the site
    % else assign the onset
    st_i = Hb(i).stimulus;
    t_en_true  = Inf; if st_i.iskey('enroute_true_site_1st')  && ~isempty(st_i('enroute_true_site_1st').onset),  t_en_true  = st_i('enroute_true_site_1st').onset(1);  end
    t_en_decoy = Inf; if st_i.iskey('enroute_decoy_site_1st') && ~isempty(st_i('enroute_decoy_site_1st').onset), t_en_decoy = st_i('enroute_decoy_site_1st').onset(1); end
    t_at_true  = Inf; if st_i.iskey('at_true_site_1st')       && ~isempty(st_i('at_true_site_1st').onset),       t_at_true  = st_i('at_true_site_1st').onset(1);       end
    t_at_decoy = Inf; if st_i.iskey('at_decoy_site_1st')      && ~isempty(st_i('at_decoy_site_1st').onset),      t_at_decoy = st_i('at_decoy_site_1st').onset(1);      end

    % This section detects the fixation baseline for the current ptp
    
    % strcmpi is case sensitive matching
    % Returns the first match in the fixation baseline list that matches
    % the current stimulus event
    idx_fix_start = find(strcmpi(cond_names, 'fixation_baseline_start') | ...
                         strcmpi(cond_names, 'fixation_baseline_start:canonical'), 1);
    idx_fix_end = find(strcmpi(cond_names, 'fixation_baseline_end') | ...
                         strcmpi(cond_names, 'fixation_baseline_end:canonical'), 1);
    
    % True or false for if the start and end exist
    has_start = ~isempty(idx_fix_start);
    has_end = ~isempty(idx_fix_end);
    
    % Pre-compute fixation weights [col_index, weight] and label for logging
    % if both the start and end fixation exist
    if has_start && has_end
        % Creates 2x2 matrix each holding -0.5 weights keep scaled to -1.0
        % total
        fix_weights = [idx_fix_start, -0.5; idx_fix_end, -0.5];
        fix_desc = 'mean(fix_start, fix_end)';
    elseif has_start
        % Assigns the full -1.0 weight
        fix_weights = [idx_fix_start, -1.0];
        fix_desc = 'fixation_baseline_start';
    elseif has_end
        % Assigns the full -1.0 weight
        fix_weights = [idx_fix_end, -1.0];
        fix_desc = 'fixation_baseline_end';
    else
        % Empty matrix as no fixation baseline is available
        fix_weights = [];
        fix_desc = '';
    end

    % Branch one: Task-Matched Baselines
    
    % Loop through each targetted pair
    for p = 1:size(task_matched_pairs, 1)

        % % Extract the target names (task-matched)
        task_name = task_matched_pairs{p, 1};
        base_name = task_matched_pairs{p, 2};
        % 
        % % Extract the column indexes
        % % idx_task = find(strcmpi(cond_names, task_name) | strcmpi(cond_names, [task_name ':canonical']), 1);
        % % When basis_with_derive.incDeriv is set to true, it adds :0X
        % idx_task = find(strcmpi(cond_names, task_name) | ...
        %         strcmpi(cond_names, [task_name ':01']) | ...
        %         strcmpi(cond_names, [task_name ':canonical']), 1);

        % Replaced for contrasts since 10 similar site contrasts with only
        % four regressors; here we pick which regressors to apply based on
        % ptps first visited site vs. when they visited a site first
        % Map contrast name (task_name) to actual GLM regressor name (reg_name)
        reg_name = task_name;
        switch task_name
            % Site-Locked (any order)
            case 'enroute_true_site_sitelocked',  reg_name = 'enroute_true_site_1st';
            case 'at_true_site_sitelocked',       reg_name = 'at_true_site_1st';
            case 'enroute_decoy_site_sitelocked', reg_name = 'enroute_decoy_site_1st';
            case 'at_decoy_site_sitelocked',      reg_name = 'at_decoy_site_1st';

            % Time-Locked (1st site overall)
            case 'enroute_first_site_timelocked'
                if t_en_true < t_en_decoy, reg_name = 'enroute_true_site_1st';
                elseif isfinite(t_en_decoy), reg_name = 'enroute_decoy_site_1st';
                else, reg_name = ''; 
                end
            case 'at_first_site_timelocked'
                if t_at_true < t_at_decoy, reg_name = 'at_true_site_1st';
                elseif isfinite(t_at_decoy), reg_name = 'at_decoy_site_1st';
                else, reg_name = ''; 
                end

            % % Site + Time-Locked (1st visit AND 1st site overall)
            % case 'enroute_true_1st_sitetime',  if ~(isfinite(t_en_true)  && t_en_true  < t_en_decoy), reg_name = ''; else, reg_name = 'enroute_true_site_1st';  end
            % case 'at_true_1st_sitetime',       if ~(isfinite(t_at_true)  && t_at_true  < t_at_decoy), reg_name = ''; else, reg_name = 'at_true_site_1st';       end
            % case 'enroute_decoy_1st_sitetime', if ~(isfinite(t_en_decoy) && t_en_decoy < t_en_true),  reg_name = ''; else, reg_name = 'enroute_decoy_site_1st'; end
            % case 'at_decoy_1st_sitetime',      if ~(isfinite(t_at_decoy) && t_at_decoy < t_at_true),  reg_name = ''; else, reg_name = 'at_decoy_site_1st';      end
        end
        if isempty(reg_name), continue; end
        
        % % Extract the column indexes (using reg_name)
        % idx_task = find(strcmpi(cond_names, reg_name) | ...
        %         strcmpi(cond_names, [reg_name ':01']) | ...
        %         strcmpi(cond_names, [reg_name ':canonical']), 1);
        % 
        % % I found out using 'disp(SubjStats_HRF(1).conditions)'
        % idx_base = find(strcmpi(cond_names, base_name) | strcmpi(cond_names, [base_name ':canonical']), 1);
        % 
        % % If the ptp had that target task
        % if ~isempty(idx_task)
        % 
        %     % Initialize a 1xK vecotr of zeros
        %     c = zeros(1, length(cond_names));
        % 
        %     % Set target weight to +1.0 
        %     c(idx_task) = 1.0;
        % 
        %     % If participant has the task-matched baseline, use it (-1.0)
        %     % Recall the -1.0 definitions before the for loop
        %     if ~isempty(idx_base)
        %         c(idx_base) = -1.0;
        %         desc_str = sprintf('%s - %s', task_name, base_name);
        %     % Fallback to fixation baseline (averaged or single) if task baseline is missing
        %     elseif ~isempty(fix_weights)
        %         for w = 1:size(fix_weights, 1)
        %             c(fix_weights(w, 1)) = fix_weights(w, 2);
        %         end
        %         desc_str = sprintf('%s - %s', task_name, fix_desc);
        %     % No baseline available
        %     else
        %         continue;
        % %     end
        % 
        %     % Try executing and storing the task-matched contrasts
        %     try
        % 
        %         % Calls ttest on channelStat returning beta, t-test, p-val
        %         % for all channels
        %         c_stats = stats_i.ttest(c);
        % 
        %         % Stores readable contrasts formula
        %         c_stats.description = desc_str;
        % 
        %         % Saves teh resulting contrasts into ptp i's pre-allocated
        %         % spot
        %         Contrasts_HRF.TaskMatched.(task_name)(i) = c_stats;
        %     % Captures any runtime errors
        %     catch ME
        %         fprintf('  [Ptp %02d] TaskMatched contrast %s failed: %s\n', i, task_name, ME.message);
        %     end
        % end
        % Route spam_pop_up - null_event_prespam to the decoupled PreSpam GLM
        if strcmpi(task_name, 'spam_pop_up') && strcmpi(base_name, 'null_event_prespam')
            active_stats = SubjStats_HRF_PreSpam(i);
            active_conds = active_stats.conditions;
        else
            active_stats = stats_i;
            active_conds = cond_names;
        end

        % Extract the column indexes (using reg_name)
        idx_task = find(strcmpi(active_conds, reg_name) | ...
            strcmpi(active_conds, [reg_name ':01']) | ...
            strcmpi(active_conds, [reg_name ':canonical']), 1);

        idx_base = find(strcmpi(active_conds, base_name) | ...
            strcmpi(active_conds, [base_name ':canonical']), 1);

        if ~isempty(idx_task)
            c = zeros(1, length(active_conds));
            c(idx_task) = 1.0;

            if ~isempty(idx_base)
                c(idx_base) = -1.0;
                desc_str = sprintf('%s - %s', task_name, base_name);
            elseif ~isempty(fix_weights) && ~strcmpi(task_name, 'spam_pop_up')
                for w = 1:size(fix_weights, 1)
                    c(fix_weights(w, 1)) = fix_weights(w, 2);
                end
                desc_str = sprintf('%s - %s', task_name, fix_desc);
            else
                continue;
            end

            try
                c_stats = active_stats.ttest(c);
                c_stats.description = desc_str;
                Contrasts_HRF.TaskMatched.(task_name)(i) = c_stats;
            catch ME
                fprintf('[Ptp %02d] TaskMatched contrast %s failed: %s\n', i, task_name, ME.message);
            end
        end
    end
    
    % Branch two: Physiological fixation baselines

    % Check if ptp has fixation period (at least one)
    if ~isempty(fix_weights)

        % Loop for each fixation period
        for t = 1:length(fixation_tasks)

            % % Extract task name
            task_name = fixation_tasks{t};
            % 
            % % Find the task regressor cond_names 
            % % idx_task = find(strcmpi(cond_names, task_name) | strcmpi(cond_names, [task_name ':canonical']), 1);
            % % When basis_with_derive.incDeriv is set to true, it adds :0X
            % idx_task = find(strcmpi(cond_names, task_name) | ...
            %         strcmpi(cond_names, [task_name ':01']) | ...
            %         strcmpi(cond_names, [task_name ':canonical']), 1);

            % Replaced for contrasts since 10 similar site contrasts with only
            % four regressors; here we pick which regressors to apply based on
            % ptps first visited site vs. when they visited a site first
            % Map contrast name (task_name) to actual GLM regressor name (reg_name)
            reg_name = task_name;
            switch task_name
                % Site-Locked (any order)
                case 'enroute_true_site_sitelocked',  reg_name = 'enroute_true_site_1st';
                case 'at_true_site_sitelocked',       reg_name = 'at_true_site_1st';
                case 'enroute_decoy_site_sitelocked', reg_name = 'enroute_decoy_site_1st';
                case 'at_decoy_site_sitelocked',      reg_name = 'at_decoy_site_1st';

                % Time-Locked (1st site overall)
                case 'enroute_first_site_timelocked'
                    if t_en_true < t_en_decoy, reg_name = 'enroute_true_site_1st';
                    elseif isfinite(t_en_decoy), reg_name = 'enroute_decoy_site_1st';
                    else, reg_name = ''; end
                case 'at_first_site_timelocked'
                    if t_at_true < t_at_decoy, reg_name = 'at_true_site_1st';
                    elseif isfinite(t_at_decoy), reg_name = 'at_decoy_site_1st';
                    else, reg_name = ''; end

                % % Site + Time-Locked (1st visit AND 1st site overall)
                % case 'enroute_true_1st_sitetime',  if ~(isfinite(t_en_true)  && t_en_true  < t_en_decoy), reg_name = ''; else, reg_name = 'enroute_true_site_1st';  end
                % case 'at_true_1st_sitetime',       if ~(isfinite(t_at_true)  && t_at_true  < t_at_decoy), reg_name = ''; else, reg_name = 'at_true_site_1st';       end
                % case 'enroute_decoy_1st_sitetime', if ~(isfinite(t_en_decoy) && t_en_decoy < t_en_true),  reg_name = ''; else, reg_name = 'enroute_decoy_site_1st'; end
                % case 'at_decoy_1st_sitetime',      if ~(isfinite(t_at_decoy) && t_at_decoy < t_at_true),  reg_name = ''; else, reg_name = 'at_decoy_site_1st';      end
            end
            if isempty(reg_name), continue; end

            % Find the task regressor cond_names (using reg_name)
            idx_task = find(strcmpi(cond_names, reg_name) | ...
                    strcmpi(cond_names, [reg_name ':01']) | ...
                    strcmpi(cond_names, [reg_name ':canonical']), 1);

            % I found out using 'disp(SubjStats_HRF(1).conditions)'
                    
            % If ptp has data for this task
            if ~isempty(idx_task)

                % New zero contrast vector - set target weight to +1.0
                c_fix = zeros(1, length(cond_names));
                c_fix(idx_task) = 1.0;
                
                % Apply fixation baseline weight(s)
                % Loop fixation weight rows
                for w = 1:size(fix_weights, 1)

                    % Assigns -0.5 to both fixation or only -1.0 if only
                    % one
                    c_fix(fix_weights(w, 1)) = fix_weights(w, 2);
                end
                
                % Run contrasts
                try

                    % Calls ttest on channelStat returning beta, t-test, p-val
                    % for all channels
                    c_stats = stats_i.ttest(c_fix);

                    % Stores readable contrasts formula
                    c_stats.description = sprintf('%s - %s', task_name, fix_desc);

                    % Saves teh resulting contrasts into ptp i's pre-allocated
                    % spot
                    Contrasts_HRF.Fixation.(task_name)(i) = c_stats;
                % Captures any runtime errors
                catch ME
                    fprintf('  [Ptp %02d] Fixation contrast %s failed: %s\n', i, task_name, ME.message);
                end
            end
        end
    else
        % No ptp should be missing both fixations
        fprintf('  [Ptp %02d] Missing both fixation periods. Skipping Option B.\n', i);
    end
end

% How long did it take since start time
t_contrast_elapsed = toc(t_contrast_start);

% Command window prompt update on length
fprintf('Dual contrasts completed in %.2f seconds!\n', t_contrast_elapsed);

%% Section E. Save Results to Derivatives

% Assign directory
% save_dir = 'C:\Users\Jalynn\Documents\GitHub\Mars_fNIRS\Output\FirstLevel'; % Laptop
save_dir = 'D:\GitHub\Mars_fNIRS\Output\FirstLevel'; % PC

% If the folder does not exist, create it
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end

% Create new file
results_file = fullfile(save_dir, 'FirstLevel_Cohort_Stats.mat');

% Command window prints and save file
fprintf('Saving results to: %s ...\n', results_file);
save(results_file, 'SubjStats_HRF', 'SubjStats_FIR', 'Contrasts_HRF');
fprintf('Saved successfully. FirstLevel.m complete.\n\n');

save(results_file, 'SubjStats_HRF', 'SubjStats_HRF_PreSpam', 'SubjStats_FIR', 'Contrasts_HRF', '-v7.3');

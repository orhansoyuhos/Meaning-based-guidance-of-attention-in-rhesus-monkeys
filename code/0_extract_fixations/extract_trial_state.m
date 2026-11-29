%% extract_trial_state.m
% Timing of the fixation period on every trial, for the analysis of engagement
% and the animals' general state (GLMM_analysis.Rmd, chunk "Engagement and
% general state").
%
%   data/recordings/<monkey>/<block>/<block>.edf   (raw EyeLink)
%   data/recordings/<monkey>/<block>/<block>.mat   (trial log: Results)
%        -> data/recordings/<monkey>/<block>/secondary_data/trial_state.csv
%
% One row per trial started, that is, per TrialStart_<n> message in the EDF:
%   Trial            trial number n, as carried by the EDF messages
%   TrialStart       onset of the fixation point (EDF time, ms)
%   FixInFP          time gaze entered the fixation window (NaN if it never did)
%   ImageOn          scene onset (NaN if the trial ended before the scene)
%   Acquired         1 if fixation was acquired
%   Aborted          1 if fixation was acquired but the scene never appeared,
%                    i.e. fixation was broken during the 500 ms fixation period
%   AcquisitionTime  FixInFP - TrialStart, in ms (NaN if not acquired)
%   Scene            scene shown on the trial, from the log row with the same
%                    trial number, as in cclab_edf_to_csv.m (empty if none)
%
% The analysis uses the first viewing block of each animal.

% Run from <capsule>/code/0_extract_fixations/; paths are resolved from the working directory.
capsuleRoot = fileparts(fileparts(pwd));
edfConverterPath = fullfile(pwd, 'edf-converter-master');
if ~isfolder(edfConverterPath), error('Edf2Mat converter path not found: %s', edfConverterPath); end
addpath(edfConverterPath);

sessions = { 'Vennie', '093025_block1'
             'Isaac',  '100225_block1' };

for iSession = 1:size(sessions, 1)
    monkey        = sessions{iSession, 1};
    recordingDate = sessions{iSession, 2};
    dataMainPath  = fullfile(capsuleRoot, 'data', 'recordings', monkey, recordingDate);
    outDir        = fullfile(dataMainPath, 'secondary_data');
    if ~isfolder(dataMainPath), error('Data main path not found: %s', dataMainPath); end

    origDir = pwd;
    cd(dataMainPath);
    edf = Edf2Mat([recordingDate '.edf']);
    cd(origDir);
    load(fullfile(dataMainPath, [recordingDate '.mat']), 'Results');

    msgs  = edf.Events.Messages.info;
    times = double(edf.Events.Messages.time);
    [startN, startT] = message_times(msgs, times, 'TrialStart');
    [fixN,   fixT]   = message_times(msgs, times, 'FixInFP');
    [imgN,   imgT]   = message_times(msgs, times, 'ImageOn');

    Trial           = startN(:);
    TrialStart      = startT(:);
    FixInFP         = lookup_time(Trial, fixN, fixT);
    ImageOn         = lookup_time(Trial, imgN, imgT);
    Acquired        = double(~isnan(FixInFP));
    Aborted         = double(Acquired & isnan(ImageOn));
    AcquisitionTime = FixInFP - TrialStart;

    % Scene labels from the log, paired by trial number as in cclab_edf_to_csv.m
    success  = logical(Results.TrialSuccess);
    logTrial = Results.TrialNum(success);
    logImage = Results.ImageShown(success);
    Scene    = repmat({''}, numel(Trial), 1);
    [inLog, logRow] = ismember(Trial, logTrial);
    for k = find(inLog & ~isnan(ImageOn))'
        [~, sceneName, ~] = fileparts(char(logImage(logRow(k))));
        Scene{k} = sceneName;
    end

    T = table(Trial, TrialStart, FixInFP, ImageOn, Acquired, Aborted, AcquisitionTime, Scene);
    outCSV = fullfile(outDir, 'trial_state.csv');
    writetable(T, outCSV);
    fprintf('%s %s: %d trials started, %d acquired, %d aborted during fixation, %d with a scene label. Wrote %s\n', ...
        monkey, recordingDate, height(T), sum(Acquired), sum(Aborted), sum(~cellfun(@isempty, Scene)), outCSV);
end


%% Helper: trial numbers and times of the EDF messages <key>_<n>.
function [n, t] = message_times(msgs, times, key)
n = []; t = [];
for i = 1:numel(msgs)
    tok = regexp(strtrim(msgs{i}), ['^' key '_(\d+)$'], 'tokens', 'once');
    if ~isempty(tok)
        n(end+1) = str2double(tok{1}); %#ok<AGROW>
        t(end+1) = times(i);           %#ok<AGROW>
    end
end
if numel(unique(n)) ~= numel(n), error('Repeated trial number in %s messages', key); end
end


%% Helper: time of each trial's message, NaN where the trial has none.
function v = lookup_time(trial, n, t)
v = nan(size(trial));
[found, loc] = ismember(trial, n);
v(found) = t(loc(found));
end

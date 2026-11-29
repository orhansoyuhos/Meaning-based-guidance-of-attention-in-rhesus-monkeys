%% cclab_edf_to_csv.m
% Stage 0 of the analysis pipeline: convert raw EyeLink recordings into the
% fixation tables.
%
%   data/recordings/<monkey>/<block>/<block>.edf   (raw EyeLink)
%   data/recordings/<monkey>/<block>/<block>.mat   (trial log: cclab, Results)
%        -> data/recordings/<monkey>/<block>/secondary_data/fixations_data.csv
%           data/recordings/<monkey>/<block>/secondary_data/trial_summary.csv
%
% Fixations are restricted to the free-viewing window of each successful trial 
% and to gaze positions falling inside the displayed image, then expressed in image-local pixel coordinates.
% EDF trials and log rows are paired by trial number, and only trials present in
% both files are kept.

% --- Define Directories ---
% Run from <capsule>/code/0_extract_fixations/; paths are resolved from the working directory.
capsuleRoot = fileparts(fileparts(pwd));

% Edf2Mat converter ships alongside this script (@Edf2Mat class + +edfmex package)
edfConverterPath = fullfile(pwd, 'edf-converter-master');
if ~isfolder(edfConverterPath), error('Edf2Mat converter path not found: %s', edfConverterPath); end
addpath(edfConverterPath);

% The four recording blocks included in the capsule
sessions = { 'Vennie', '093025_block1'
             'Vennie', '093025_block2'
             'Isaac',  '100225_block1'
             'Isaac',  '100225_block2' };

for iSession = 1:size(sessions, 1)
    monkey        = sessions{iSession, 1};
    recordingDate = sessions{iSession, 2};

    dataMainPath = fullfile(capsuleRoot, 'data', 'recordings', monkey, recordingDate);
    outDir       = fullfile(dataMainPath, 'secondary_data');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    dataName = [recordingDate '.edf'];
    matFile  = fullfile(dataMainPath, [recordingDate '.mat']);

    % --- Load EDF Data and Experiment Parameters ---
    origDir = pwd;
    if ~isfolder(dataMainPath), error('Data main path not found: %s', dataMainPath); end
    cd(dataMainPath);
    if ~isfile(dataName), error('EDF file not found: %s', fullfile(dataMainPath,dataName)); end
    edf = Edf2Mat(dataName);
    cd(origDir);
    if ~isfile(matFile), error('MAT file not found: %s', matFile); end

    % cclab and Results are stored inside the .mat trial log
    load(matFile, 'cclab', 'Results');
    timeForView = cclab.durations.t_freeview * 1000;

    % --- Parameters for helper_edf_to_csv ---
    eventKey     = 'DotOff';
    trialSuccess = logical(Results.TrialSuccess);
    [freeViewTimes, imageShown] = helper_pair_trials(edf, eventKey, Results, [monkey ' ' recordingDate]);
    tmp_imgRect  = Results.ImageRect(trialSuccess);
    imgRect      = tmp_imgRect{1};
    outCSV       = fullfile(outDir, 'fixations_data.csv');

    % --- Call the Function to Export Fixations ---
    fprintf('Exporting fixations: %s / %s', monkey, recordingDate);
    helper_edf_to_csv(edf, freeViewTimes, timeForView, imageShown, imgRect, outCSV);
    fprintf('Export complete: %s', outCSV);

    % --- Per-trial summary: time budget, off-image fixations ---
    % Reports how the 5 s viewing window is spent (fixation / saccade / blink)
    % and how much gaze falls on the gray background outside the image.
    % Written to its own file, separate from fixations_data.csv.
    outSummaryCSV = fullfile(outDir, 'trial_summary.csv');
    helper_edf_trial_summary(edf, freeViewTimes, timeForView, imageShown, imgRect, outSummaryCSV);
end


%% Helper function to export fixations from EyeLink EDF to CSV.
function helper_edf_to_csv(edf, freeViewTimes, timeForView, imageShown, imgRect, outCSV)
% Fixations are filtered to be within the provided imgRect (screen coordinates),
% and their coordinates are saved as local to that imgRect's top-left.
%
% Inputs:
%   edf          - Structure from Edf2Mat.
%   freeViewTimes - Start time of each free-viewing window, from
%                  helper_pair_trials.
%   timeForView  - Duration of free viewing (ms).
%   imageShown   - Image filenames, one per entry of freeViewTimes.
%   imgRect      - 4-element vector [xmin, ymin, xmax, ymax] defining the
%                  image's display area in screen coordinates.
%   outCSV       - Output CSV filepath.

if isempty(imgRect) || numel(imgRect) ~= 4
    error('helper_edf_to_csv: Input imgRect must be a 4-element vector [xmin, ymin, xmax, ymax].');
end

% Screen coordinates of the image boundaries from input imgRect
img_screen_xmin = imgRect(1);
img_screen_ymin = imgRect(2);
img_screen_xmax = imgRect(3);
img_screen_ymax = imgRect(4);

% Dimensions of the image display area based on imgRect
img_display_width  = img_screen_xmax - img_screen_xmin;
img_display_height = img_screen_ymax - img_screen_ymin;

if img_display_width <= 0 || img_display_height <= 0
    error('helper_edf_to_csv: imgRect has invalid width or height (xmin >= xmax or ymin >= ymax).');
end

% 1) Free-viewing events, already paired with the log
nTrials = length(freeViewTimes);
if nTrials == 0
    fprintf('No valid trials found. CSV will be empty.\n');
    writetable(table('Size',[0 7],'VariableTypes',{'double','cell','double','double','double','double','cell'},...
        'VariableNames', {'Subject', 'Scene', 'FixationNumber', 'x', 'y', 'Duration', 'Task'}), outCSV);
    fprintf('Wrote empty table to %s\n', outCSV);
    return;
end

% 2) Build a table of all fixations
SubjectList = []; SceneList = {}; FixNumList = [];
xList = []; yList = []; DurList = []; TaskList = {};
globalFixCounter = 0;

for iTrial = 1:nTrials
    startTime_local = freeViewTimes(iTrial);
    endTime_local   = startTime_local + timeForView;

    rawSceneName = imageShown{iTrial};
    [~, sceneNameNoExt, ~] = fileparts(rawSceneName);
    fixNumThisTrial = 0;

    fixIndicesInWindow = find(edf.Events.Efix.start >= startTime_local & ...
        edf.Events.Efix.start <= endTime_local);

    for k_idx = 1:length(fixIndicesInWindow)
        fix_event_idx = fixIndicesInWindow(k_idx);
        curX_screen = round(edf.Events.Efix.posX(fix_event_idx));
        curY_screen = round(edf.Events.Efix.posY(fix_event_idx));
        curDuration = edf.Events.Efix.duration(fix_event_idx);

        % Check if fixation (screen coords) is within the provided imgRect.
        % imgRect [xmin, ymin, xmax, ymax] comes from Psychtoolbox destinationRect,
        % where xmax and ymax are exclusive upper bounds.
        % Thus, the check is xmin <= x < xmax and ymin <= y < ymax.
        if curX_screen >= img_screen_xmin && curX_screen < img_screen_xmax && ...
                curY_screen >= img_screen_ymin && curY_screen < img_screen_ymax

            float_curX_imgLocal = curX_screen - img_screen_xmin;
            float_curY_imgLocal = curY_screen - img_screen_ymin;

            % Conditional rounding for X coordinate
            rounded_x = round(float_curX_imgLocal);
            if rounded_x == img_display_width % Check if rounding hit the exclusive upper bound
                final_x_to_store = img_display_width - 1; % Correct to max valid 0-based index
            else
                final_x_to_store = rounded_x;
            end

            % Conditional rounding for Y coordinate
            rounded_y = round(float_curY_imgLocal);
            if rounded_y == img_display_height % Check if rounding hit the exclusive upper bound
                final_y_to_store = img_display_height - 1; % Correct to max valid 0-based index
            else
                final_y_to_store = rounded_y;
            end

            fixNumThisTrial = fixNumThisTrial + 1;
            globalFixCounter = globalFixCounter + 1;
            SubjectList(globalFixCounter, 1) = 1;
            SceneList{globalFixCounter, 1} = sceneNameNoExt;
            FixNumList(globalFixCounter, 1) = fixNumThisTrial;
            xList(globalFixCounter, 1) = final_x_to_store;
            yList(globalFixCounter, 1) = final_y_to_store;
            DurList(globalFixCounter, 1) = curDuration;
            TaskList{globalFixCounter, 1} = 'freeviewing';
        end
    end
end

if globalFixCounter > 0
    T = table(SubjectList, SceneList, FixNumList, xList, yList, DurList, TaskList, ...
        'VariableNames', {'Subject', 'Scene', 'FixationNumber', 'x', 'y', 'Duration', 'Task'});
else
    T = table('Size',[0 7],'VariableTypes',{'double','cell','double','double','double','double','cell'},...
        'VariableNames', {'Subject', 'Scene', 'FixationNumber', 'x', 'y', 'Duration', 'Task'});
end
writetable(T, outCSV);
fprintf('Wrote %d fixations to %s\n', height(T), outCSV);
end


%% Helper function: per-trial summary of the viewing window.
function helper_edf_trial_summary(edf, freeViewTimes, timeForView, imageShown, imgRect, outCSV)
% Companion to helper_edf_to_csv. Uses exactly the same trial window and the same
% in-image test, so the fixation counts here reconcile with fixations_data.csv.
%
% Columns written:
%   Scene                       trial identity; rows are in presentation order
%   fix_ms, sacc_ms, blink_ms   time inside the window spent in each event type.
%                               Blinks are nested inside saccades in the
%                               EyeLink event scheme, so blink_ms is contained in
%                               sacc_ms and must not be added to it.
%   n_fix_in_image, n_fix_margin, dur_fix_in_image, dur_fix_margin
%   first_fix_duration          the first fixation after scene onset, excluded downstream
%   engagement_ms               dur_fix_in_image minus first_fix_duration; this
%                               reproduces the Engagement variable used in the GLMMs,
%                               before z-scoring

img_xmin = imgRect(1); img_ymin = imgRect(2);
img_xmax = imgRect(3); img_ymax = imgRect(4);

% --- Event arrays (tolerate absence of an explicit .end field) ---
fixS = double(edf.Events.Efix.start(:));
fixD = double(edf.Events.Efix.duration(:));
if isfield(edf.Events.Efix, 'end'), fixE = double(edf.Events.Efix.end(:)); else, fixE = fixS + fixD; end
fixX = double(edf.Events.Efix.posX(:));
fixY = double(edf.Events.Efix.posY(:));

sacS = double(edf.Events.Esacc.start(:));
if isfield(edf.Events.Esacc, 'end'), sacE = double(edf.Events.Esacc.end(:));
else, sacE = sacS + double(edf.Events.Esacc.duration(:)); end

bliS = double(edf.Events.Eblink.start(:));
if isfield(edf.Events.Eblink, 'end'), bliE = double(edf.Events.Eblink.end(:));
else, bliE = bliS + double(edf.Events.Eblink.duration(:)); end

% --- Trial onsets, the same trials as helper_edf_to_csv ---
nTrials = length(freeViewTimes);

Scene = cell(nTrials,1);
[fix_ms, sacc_ms, blink_ms, ...
 n_fix_in_image, n_fix_margin, dur_fix_in_image, dur_fix_margin, ...
 first_fix_duration, engagement_ms] = deal(nan(nTrials,1));

overlapMs = @(s, e, lo, hi) sum(max(0, min(e, hi) - max(s, lo)));

for iTrial = 1:nTrials
    lo = freeViewTimes(iTrial);
    hi = lo + timeForView;

    [~, sceneNameNoExt, ~] = fileparts(imageShown{iTrial});
    Scene{iTrial} = sceneNameNoExt;

    % Time budget. Uses (end - start), the same convention as Efix.duration.
    fix_ms(iTrial)   = overlapMs(fixS, fixE, lo, hi);
    sacc_ms(iTrial)  = overlapMs(sacS, sacE, lo, hi);
    blink_ms(iTrial) = overlapMs(bliS, bliE, lo, hi);

    % Fixations selected exactly as in helper_edf_to_csv
    inWin = find(fixS >= lo & fixS <= hi);
    xr = round(fixX(inWin));
    yr = round(fixY(inWin));
    isImg = xr >= img_xmin & xr < img_xmax & yr >= img_ymin & yr < img_ymax;

    idxImg = inWin(isImg);
    idxMar = inWin(~isImg);

    n_fix_in_image(iTrial)   = numel(idxImg);
    n_fix_margin(iTrial)     = numel(idxMar);
    dur_fix_in_image(iTrial) = sum(fixD(idxImg));
    dur_fix_margin(iTrial)   = sum(fixD(idxMar));

    if ~isempty(idxImg)
        first_fix_duration(iTrial) = fixD(idxImg(1));
        engagement_ms(iTrial)      = dur_fix_in_image(iTrial) - first_fix_duration(iTrial);
    end
end

T = table(Scene, fix_ms, sacc_ms, blink_ms, ...
    n_fix_in_image, n_fix_margin, dur_fix_in_image, dur_fix_margin, ...
    first_fix_duration, engagement_ms);
writetable(T, outCSV);
fprintf('Wrote %d trial summaries to %s\n', height(T), outCSV);
end


%% Helper function: pair EDF free-viewing events with log rows by trial number.
function [freeViewTimes, imageShown] = helper_pair_trials(edf, eventKey, Results, label)
% Each free-viewing message carries its trial number ('DotOff_151') and the log
% has a TrialNum column. Pairing on that number keeps a trial missing from either
% file from shifting the image labels of the trials after it. Only trials present
% in both are kept, and any others are reported.

freeViewTimes = [];
edfTrial = [];
for iMsg = 1:length(edf.Events.Messages.info)
    msg = edf.Events.Messages.info{iMsg};
    if contains(msg, eventKey)
        tok = regexp(msg, [eventKey '_(\d+)'], 'tokens', 'once');
        if isempty(tok), error('No trial number in EDF message: %s', msg); end
        freeViewTimes(end+1) = edf.Events.Messages.time(iMsg); %#ok<AGROW>
        edfTrial(end+1) = str2double(tok{1}); %#ok<AGROW>
    end
end
if numel(unique(edfTrial)) ~= numel(edfTrial), error('Repeated trial number in the EDF: %s', label); end

success  = logical(Results.TrialSuccess);
logTrial = Results.TrialNum(success);
logImage = Results.ImageShown(success);
if numel(unique(logTrial)) ~= numel(logTrial), error('Repeated trial number in the log: %s', label); end

[inLog, logRow] = ismember(edfTrial, logTrial);
fprintf('\n%s: %d EDF trials, %d successful log rows, %d paired. In the EDF only: %s. In the log only: %s.\n', ...
    label, numel(edfTrial), numel(logTrial), sum(inLog), ...
    mat2str(edfTrial(~inLog)), mat2str(setdiff(logTrial(:)', edfTrial)));

freeViewTimes = freeViewTimes(inLog);
imageShown    = logImage(logRow(inLog));
end

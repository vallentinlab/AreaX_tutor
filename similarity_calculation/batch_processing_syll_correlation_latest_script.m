%% go through each file of continuous_similarity_scores, load all_onset_offset_info
%run code for spectrogram crosscorrelations and store all comparisons in a 
%matrix in the same folder with the name of the folder:

%% Select the main folder
main_folder = uigetdir(pwd, 'Select the main folder');

if isequal(main_folder, 0)
    error('No folder was selected.');
end


%% Find all first-level subfolders
first_level_info = dir(main_folder);

first_level_info = first_level_info( ...
    [first_level_info.isdir] & ...
    ~ismember({first_level_info.name}, {'.', '..'}) );


%% Loop through the first-level folders
for i = 1:numel(first_level_info)

    first_level_name = first_level_info(i).name;
    first_level_path = fullfile(main_folder, first_level_name);

    fprintf('\nFirst-level folder %d/%d: %s\n', ...
        i, numel(first_level_info), first_level_name);


    %% Find folders inside this first-level folder
    second_level_info = dir(first_level_path);

    second_level_info = second_level_info( ...
        [second_level_info.isdir] & ...
        ~ismember({second_level_info.name}, {'.', '..'}) );

    fprintf('Number of folders found: %d\n', numel(second_level_info));


   for j = 1:numel(second_level_info)

    current_folder_name = second_level_info(j).name;

    current_folder_path = fullfile( ...
        first_level_path, current_folder_name);

    fprintf('  Processing: %s\n', current_folder_path);


    %% Load all_onset_offset_info.mat
    source_file = fullfile(current_folder_path, ...
        'all_onset_offset_info.mat');

    if ~isfile(source_file)
        warning('File does not exist: %s', source_file);
        continue
    end

    loaded_data = load(source_file);
    variable_names = fieldnames(loaded_data);

     all_onset_offset_info_juvenile = ...
            loaded_data.all_onset_offset_info_juvenile;
        
     all_onset_offset_info_tutor = ...
            loaded_data.all_onset_offset_info_tutor;

    %% Remove the output from the previous iteration
    clear all_comparisons_new

        %% Clear the output left over from the previous folder
        clear all_comparisons_new


        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

       %% from this, find unique juvenile and tutor syllables:

syllable_labels_juvenile = ...
    string(all_onset_offset_info_juvenile.Syllable_label);
unique_juvenile_labels = unique(syllable_labels_juvenile,'stable');

syllable_labels_tutor = ...
    string(all_onset_offset_info_tutor.Syllable_label);
unique_tutor_labels = unique(syllable_labels_tutor,'stable');


%% sort all data according to syllables, meaning all A together and so on and do similarity comparisons:
fs = 44100;

windowLength = 1024;
noverlap = 1000;
nfft = 1024;

frequencyMin = 500;
frequencyMax = 7500;

targetTimeBins = 100;
% Ignore weak energy more than 40 dB below each syllable maximum.
dynamicRangeDB = 40;
silenceThreshold = 0.05;


all_comparisons_new_new={};
for i_tutor=1:length(unique_tutor_labels)
     %find where tutor syllable 'A' is:
     clear idx_tutor
     idx_tutor=find(syllable_labels_tutor == unique_tutor_labels(i_tutor));
    %load all entries with a given tutor syllable i.e. all idx entries
    clear padded_sylls_tutor
    % Initialize explicitly. Otherwise, if every rendition is skipped,
    % padded_sylls_tutor is never created and the comparison block fails.
    padded_sylls_tutor = cell(length(idx_tutor),1);
    
     for given_tutor_syll=1:length(idx_tutor)
     sound_filename=all_onset_offset_info_tutor.sound_file(idx_tutor(given_tutor_syll));
    [~, name, ext] = fileparts(char(sound_filename));
    modified=[name '.wav'];
    [y,fs]=audioread(modified);
     
    targetRMS = 0.1;   % try 0.05–0.2 depending on loudness you want

    rmsVal = sqrt(mean(y.^2, 'all'));
    
    if rmsVal > 0
        y_norm = (targetRMS / rmsVal) * y;
    else
        y_norm = y;
    end
    
    % Avoid clipping after scaling
    peak = max(abs(y_norm), [], 'all');
    if peak > 1
        y_norm = y_norm / peak;
    end
 
    syll_onset=round(all_onset_offset_info_tutor.onset(idx_tutor(given_tutor_syll))-20*44100/1000);
    syll_offset=round(all_onset_offset_info_tutor.offset(idx_tutor(given_tutor_syll))+20*44100/1000);
    syll_onset=max(1,syll_onset);
    syll_offset=min(length(y_norm),syll_offset);

    if syll_offset <= syll_onset
        warning('Invalid tutor onset/offset in row %d.',idx_tutor(given_tutor_syll));
        continue
    end
    syll_window=y_norm(syll_onset:syll_offset);
   
    y=syll_window;
    envelope = movmean(abs(y),round(0.005*fs));
    maximumEnvelope = max(envelope);

    if maximumEnvelope <= 0
        fprintf('Tutor rendition %d skipped: no signal.\n',given_tutor_syll);
        continue
    end

    activeSamples = find(envelope > silenceThreshold*maximumEnvelope);

     if isempty(activeSamples)
        fprintf('Tutor rendition %d skipped: no active samples.\n',given_tutor_syll);
        continue
    end

     y = y(activeSamples(1):activeSamples(end));

    % Ensure that the signal is long enough for spectrogram().
    if length(y) < windowLength
        y(end+1:windowLength) = 0;
    end

   
    % Calculate power spectrogram.
    [S,F,~] = spectrogram(y,hamming(windowLength), ...
        noverlap,nfft,fs);

    S = abs(S).^2;

    % Keep only 500-7500 Hz.
    keepFrequencies = F >= frequencyMin & F <= frequencyMax;
    S = S(keepFrequencies,:);

    % Convert to relative decibels.
    S = 10*log10(S + eps);
    S = S - max(S(:));

    % Limit dynamic range and scale values from 0 to 1.
    S(S < -dynamicRangeDB) = -dynamicRangeDB;
    S = (S + dynamicRangeDB)./dynamicRangeDB;

    % Resize only the time dimension.
    if size(S,2) == 1
        Sfixed = repmat(S,1,targetTimeBins);
    else
        originalTime = linspace(0,1,size(S,2));
        commonTime = linspace(0,1,targetTimeBins);
        Sfixed = interp1(originalTime,S',commonTime,'linear')';
    end
    
    padded_sylls_tutor{given_tutor_syll}=Sfixed;
    clear Sfixed y
     end
   %% for this specific tutor syll, load all juvenile sylls one by one:
   
    for j_juv=1:length(unique_juvenile_labels) % loops through juvenile syllables
        
        max_sim = -inf;
        all_s=[];

         clear idx_juv
         idx_juv=find(syllable_labels_juvenile == unique_juvenile_labels(j_juv));
         %load all entries with a given tutor syllable i.e. all idx entries
         clear padded_sylls_juv
         % Initialize even when every juvenile rendition is later skipped.
         padded_sylls_juv = cell(length(idx_juv),1);
         
         
     for given_juv_syll=1:length(idx_juv)
     sound_filename=all_onset_offset_info_juvenile.sound_file(idx_juv(given_juv_syll));
    [~, name, ext] = fileparts(char(sound_filename));
    modified=[name '.wav'];
    [y,fs]=audioread(modified);
     
    targetRMS = 0.1;   % try 0.05–0.2 depending on loudness you want

    rmsVal = sqrt(mean(y.^2, 'all'));
    
    if rmsVal > 0
        y_norm = (targetRMS / rmsVal) * y;
    else
        y_norm = y;
    end
    
    % Avoid clipping after scaling
    peak = max(abs(y_norm), [], 'all');
    if peak > 1
        y_norm = y_norm / peak;
    end
 
    syll_onset=round(all_onset_offset_info_juvenile.onset(idx_juv(given_juv_syll))-20*44100/1000);
    syll_offset=round(all_onset_offset_info_juvenile.offset(idx_juv(given_juv_syll))+20*44100/1000);
    syll_onset=max(1,syll_onset);
    syll_offset=min(length(y_norm),syll_offset);

    if syll_offset <= syll_onset
        warning('Invalid juvenile onset/offset in row %d.',idx_juv(given_juv_syll));
        continue
    end
    syll_window=y_norm(syll_onset:syll_offset);
   
     y=syll_window;
    envelope = movmean(abs(y),round(0.005*fs));
     maximumEnvelope = max(envelope);

    if maximumEnvelope <= 0
        fprintf('Juvenile rendition %d skipped: no signal.\n',given_juv_syll);
        continue
    end

    activeSamples = find(envelope > silenceThreshold*maximumEnvelope);

     if isempty(activeSamples)
        fprintf('Juvenile rendition %d skipped: no active samples.\n',given_juv_syll);
        continue
    end

     y = y(activeSamples(1):activeSamples(end));

    % Ensure that the signal is long enough for spectrogram().
    if length(y) < windowLength
        y(end+1:windowLength) = 0;
    end

   
    % Calculate power spectrogram.
    [S,F,~] = spectrogram(y,hamming(windowLength), ...
        noverlap,nfft,fs);

    S = abs(S).^2;

    % Keep only 500-7500 Hz.
    keepFrequencies = F >= frequencyMin & F <= frequencyMax;
    S = S(keepFrequencies,:);

    % Convert to relative decibels.
    S = 10*log10(S + eps);
    S = S - max(S(:));

    % Limit dynamic range and scale values from 0 to 1.
    S(S < -dynamicRangeDB) = -dynamicRangeDB;
    S = (S + dynamicRangeDB)./dynamicRangeDB;

    % Resize only the time dimension.
    if size(S,2) == 1
        Sfixed = repmat(S,1,targetTimeBins);
    else
        originalTime = linspace(0,1,size(S,2));
        commonTime = linspace(0,1,targetTimeBins);
        Sfixed = interp1(originalTime,S',commonTime,'linear')';
    end
    
    padded_sylls_juv{given_juv_syll}=Sfixed;
    clear Sfixed y
     end
    %for a given tutor syllable, compute cosine similarity between all
    %renditions of this tutor syllable with all renditions of this juvenile
    %syllable:
    
    %% -----------------------------------------------------------------------
    
%

%% All tutor renditions versus all juvenile renditions
% The spectrograms stored above are already:
%   1) log-power spectrograms;
%   2) restricted to 500-7500 Hz; and
%   3) resized to targetTimeBins.
% Therefore, do not interpolate them again and do not use shifted corr2.

nTutor = length(padded_sylls_tutor);
nJuvenile = length(padded_sylls_juv);

%similarityMatrix = nan(nTutor,nJuvenile);
max_sim = -inf;
all_s=[];


for i_1 = 1:nTutor

    % A rendition can be empty if it was skipped during preprocessing.
    if i_1 > length(padded_sylls_tutor) || ...
            isempty(padded_sylls_tutor{i_1})
        continue
    end

    tutorS = padded_sylls_tutor{i_1};
   % tutorVector = tutorS(:);

    % Centering removes the common positive spectrogram background that
    % otherwise makes unrelated syllables receive high cosine scores.
%     tutorVector = tutorVector - mean(tutorVector);
%     tutorNorm = norm(tutorVector);
% 
%     if tutorNorm <= 0 || any(~isfinite(tutorVector))
%         continue
%     end
% 
%     % Unit-length vector for cosine similarity.
%     tutorVector = tutorVector./tutorNorm;

    for j_2 = 1:nJuvenile

        if j_2 > length(padded_sylls_juv) || ...
                isempty(padded_sylls_juv{j_2})
            continue
        end

        juvenileS = padded_sylls_juv{j_2};

        % Both spectrograms should have identical frequency and time sizes.
        if ~isequal(size(tutorS),size(juvenileS))
            warning(['Tutor and juvenile spectrogram dimensions differ ' ...
                'for pair %d,%d. Pair skipped.'],i_1,j_2);
            continue
        end

%         juvenileVector = juvenileS(:);
%         juvenileVector = juvenileVector - mean(juvenileVector);
%         juvenileNorm = norm(juvenileVector);
% 
%         if juvenileNorm <= 0 || any(~isfinite(juvenileVector))
%             continue
%         end
% 
%         juvenileVector = juvenileVector./juvenileNorm;

         s = corr2(tutorS,juvenileS);
         if s > max_sim
         max_sim = s;
         end
         all_s(end+1)=s;
    end
end

% Do not clip the values. Centered cosine similarity ranges from -1 to 1.

%validScores = similarityMatrix(isfinite(similarityMatrix));

% if isempty(validScores)
%     medianSimilarity = NaN;
%     meanSimilarity = NaN;
%     numberComparisons = 0;
% else
%     medianSimilarity = median(validScores);
%     meanSimilarity = mean(validScores);
%     numberComparisons = length(validScores);
% end

% One cell for each tutor-label x juvenile-label combination.
medianSimilarity=median(all_s);
all_comparisons_new_new{i_tutor,j_juv} = medianSimilarity;

fprintf(['Tutor label %d/%d versus juvenile label %d/%d: ' ...
    'median = %.4f'], ...
    i_tutor,length(unique_tutor_labels), ...
    j_juv,length(unique_juvenile_labels), ...
    medianSimilarity);

     end
clear padded_sylls_tutor padded_sylls_juv
end



        %% Confirm that the analysis produced the output
        if ~exist('all_comparisons_new_new', 'var')
            warning(['The code did not create all_comparisons ' ...
                'for folder: %s'], current_folder_path);
            continue
        end


        %% Construct a valid output filename
        safe_folder_name = regexprep( ...
            current_folder_name, '[^\w-]', '_');

        output_filename = sprintf( ...
            'all_comparisons_new_new_%s.mat', safe_folder_name);

        output_path = fullfile( ...
            current_folder_path, output_filename);


        %% Save in the folder currently being processed
        save(output_path, 'all_comparisons_new_new', '-v7.3');

        fprintf('    Saved: %s\n', output_filename);

   end
    
   clearvars -except main_folder first_level_info second_level_info first_level_path i j
end

fprintf('\nFinished processing all folders.\n');
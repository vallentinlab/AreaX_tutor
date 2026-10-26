%% ==========================================================
% PARAMETERS
% =========================================================


%% load relevant files:

[pathname] = uigetdir('DIRECTORY FOR FILES');
eval(['cd ' pathname]);

filelist = dir('*.mat'); %detects all files ending with .mat

for iteration=43:length(filelist)

% Load file
filename = fullfile(pathname,filelist(iteration).name);
load(filename)

%% Pre-requisites
pre_silence  = 1000;   % ms
post_silence = 1000;   % ms

Fs = 40000;            % Hz
samplesPerMs = Fs/1000;    % = 40

pretime  = pre_silence  * samplesPerMs;
posttime = post_silence * samplesPerMs;

% Stimulus duration
stimSamples = length(traces{1,1}) - pretime - posttime;
stim_length = stimSamples / samplesPerMs;     % milliseconds

nTrials   = numel(traces);
winSize   = 10;       % ms
nShuffle  = 1000;

figure(iteration)
subplot(10,1,1:2)

spectrogram((playback{1,2}),256,100,[],40000,'yaxis');
  
ylim([0.5 7.5]);
xlim([0.25 2])

 colorbar off
% 
 myColorMap = jet; % Make a copy of jet.
% 
% % Assign black(all 0's) to black (the first row in myColorMap).
 myColorMap(1, :) = [0 0 0];
 colormap(myColorMap)
 caxis([-45 0])
% 
% song_envelope=smooth(abs(hilbert(playback{1,1})),50);
% 
    h = gca;
%    %h.XAxis.Visible = 'off';
%    set(gca,'fontsize',5)
%    hold on
   box off
%% Raster preparation

number = numel(traces);

silence_matrix  = zeros(number,pre_silence);
playback_matrix = zeros(number,round(stim_length));

for k = 1:number

    % High-pass filter
    mVS = traces{1,k}(:,1) - smooth(traces{1,k}(:,1),Fs/80);

    thresh = 10;

    % Playback spikes (search in samples)
    [~,time_spike_playback] = findpeaks( ...
        mVS(pretime+1 : pretime+stimSamples), ...
        'MinPeakHeight',thresh,...
        'MinPeakDistance',80);

    % Convert samples to milliseconds
    time_spike_playback = ceil(time_spike_playback/samplesPerMs);

    % Remove any spikes outside playback matrix
    time_spike_playback = time_spike_playback( ...
        time_spike_playback >= 1 & ...
        time_spike_playback <= size(playback_matrix,2));

    % Baseline spikes
    [~,time_spike_pre_playback] = findpeaks( ...
        mVS(1:pretime), ...
        'MinPeakHeight',thresh,...
        'MinPeakDistance',80);

    % Convert samples to milliseconds
    time_spike_pre_playback = ceil(time_spike_pre_playback/samplesPerMs);

    % Remove any spikes outside baseline matrix
    time_spike_pre_playback = time_spike_pre_playback( ...
        time_spike_pre_playback >= 1 & ...
        time_spike_pre_playback <= size(silence_matrix,2));

    % Fill raster matrices
    silence_matrix(k,time_spike_pre_playback) = 1;
    playback_matrix(k,time_spike_playback) = 1;

    %% Raster plot

    all_spikes = [time_spike_pre_playback;
                  pre_silence + time_spike_playback];

    subplot(10,1,3:5)

    if isempty(all_spikes)
        continue

    elseif numel(all_spikes)==2

        line([all_spikes(1) all_spikes(1)],[k-1 k], ...
            'Color','k','LineWidth',1)

        line([all_spikes(2) all_spikes(2)],[k-1 k], ...
            'Color','k','LineWidth',1)

    else

        line([all_spikes all_spikes],[k-1 k], ...
            'Color','k','LineWidth',1)

    end

    hold on

end

xlim([250 2000])
xline(1000,'k--','LineWidth',1.5)

%% ==========================================================
% COMPUTE ACTUAL PSTH - PLAYBACK
% 10 ms sliding window, 1 ms step
% ==========================================================

nTrials = size(playback_matrix,1);

nBins = size(playback_matrix,2) - winSize + 1;

actualPSTH = zeros(1,nBins);

for t = 1:nBins

    spikeCount = sum(playback_matrix(:,t:t+winSize-1),'all');

    actualPSTH(t) = spikeCount/nTrials;

end

% Convert to Hz
actualPSTH = actualPSTH * (1000/winSize);


%% ==========================================================
% SHUFFLE DISTRIBUTION
% ==========================================================

all_shuffled_PSTH = zeros(nShuffle,nBins);

for sh = 1:nShuffle

    shuffled_data = zeros(size(playback_matrix));

    for tr = 1:nTrials

        shiftAmount = randi(size(playback_matrix,2));

        shuffled_data(tr,:) = circshift( ...
            playback_matrix(tr,:),shiftAmount);

    end


    shuffled_PSTH = zeros(1,nBins);

    for t = 1:nBins

        spikeCount = sum(shuffled_data(:,t:t+winSize-1),'all');

        shuffled_PSTH(t) = spikeCount/nTrials;

    end

    % Hz conversion
    all_shuffled_PSTH(sh,:) = shuffled_PSTH*(1000/winSize);

end


%% ==========================================================
% SIGNIFICANCE
% ==========================================================

upperThresh = prctile(all_shuffled_PSTH,99,1);

lowerThresh = prctile(all_shuffled_PSTH,1,1);


sigMaskExc = actualPSTH > upperThresh;
sigMaskSup = actualPSTH < lowerThresh;


%% ==========================================================
% REMOVE EVENTS <5 ms
% ==========================================================

cleanSigMaskExc = false(size(sigMaskExc));

CC = bwconncomp(sigMaskExc);

for k = 1:CC.NumObjects

    idx = CC.PixelIdxList{k};

    if length(idx)>=5
        cleanSigMaskExc(idx)=true;
    end

end


cleanSigMaskSup = false(size(sigMaskSup));

CC = bwconncomp(sigMaskSup);

for k = 1:CC.NumObjects

    idx = CC.PixelIdxList{k};

    if length(idx)>=5
        cleanSigMaskSup(idx)=true;
    end

end


%% ==========================================================
% FIND WINDOWS
% ==========================================================

dExc = diff([0 cleanSigMaskExc 0]);

sigStartsExc = find(dExc==1);
sigEndsExc = find(dExc==-1)-1;


dSup = diff([0 cleanSigMaskSup 0]);

sigStartsSup = find(dSup==1);
sigEndsSup = find(dSup==-1)-1;

%% ==========================================================
% SAVE PLAYBACK WINDOWS
% ==========================================================

significant_windows{iteration,1}=filename;

significant_windows{iteration,4}=sigStartsExc;
significant_windows{iteration,5}=sigEndsExc;

significant_windows{iteration,6}=sigStartsSup;
significant_windows{iteration,7}=sigEndsSup;



%% ==========================================================
% BASELINE PSTH
% ==========================================================

nBins_baseline = size(silence_matrix,2)-winSize+1;

actualPSTH_baseline=zeros(1,nBins_baseline);


for t=1:nBins_baseline

    spikeCount=sum(silence_matrix(:,t:t+winSize-1),'all');

    actualPSTH_baseline(t)=spikeCount/nTrials;

end


actualPSTH_baseline=actualPSTH_baseline*(1000/winSize);



%% ==========================================================
% BASELINE SHUFFLE
% ==========================================================

all_shuffled_PSTH_baseline=zeros(nShuffle,nBins_baseline);


for sh=1:nShuffle

    shuffled_data=zeros(size(silence_matrix));

    for tr=1:nTrials

        shiftAmount=randi(size(silence_matrix,2));

        shuffled_data(tr,:)=circshift( ...
            silence_matrix(tr,:),shiftAmount);

    end


    shuffled_PSTH=zeros(1,nBins_baseline);


    for t=1:nBins_baseline

        spikeCount=sum(shuffled_data(:,t:t+winSize-1),'all');

        shuffled_PSTH(t)=spikeCount/nTrials;

    end


    all_shuffled_PSTH_baseline(sh,:)= ...
        shuffled_PSTH*(1000/winSize);

end



%% ==========================================================
% BASELINE SIGNIFICANCE
% ==========================================================

upperThresh_baseline = prctile( ...
    all_shuffled_PSTH_baseline,99,1);


sigMask_baseline = actualPSTH_baseline > upperThresh_baseline;


CC=bwconncomp(sigMask_baseline);

cleanSigMask_baseline=false(size(sigMask_baseline));


for k=1:CC.NumObjects

    idx=CC.PixelIdxList{k};

    if length(idx)>=5

        cleanSigMask_baseline(idx)=true;

    end

end


d=diff([0 cleanSigMask_baseline 0]);

sigStarts_baseline=find(d==1);

sigEnds_baseline=find(d==-1)-1;

%% ==========================================================
% COMBINED BASELINE + PLAYBACK PSTH
% ==========================================================

subplot(10,1,6:7)

hold on


%% Create continuous time axis

baseline_time = 1:length(actualPSTH_baseline);

playback_time = pre_silence + (1:length(actualPSTH));


%% Combine PSTH

combined_time = [baseline_time playback_time];

combined_PSTH = [actualPSTH_baseline actualPSTH];


%% Plot significant baseline windows

yMax = max(combined_PSTH)*1.2;


for i = 1:length(sigStarts_baseline)

    x = [sigStarts_baseline(i) ...
         sigEnds_baseline(i) ...
         sigEnds_baseline(i) ...
         sigStarts_baseline(i)];

    y = [0 0 yMax yMax];

    patch(x,y,'k',...
        'FaceAlpha',0.25,...
        'EdgeColor','none');

end



%% Plot significant playback excitation windows

for i = 1:length(sigStartsExc)

    x = [playback_time(sigStartsExc(i)) ...
         playback_time(sigEndsExc(i)) ...
         playback_time(sigEndsExc(i)) ...
         playback_time(sigStartsExc(i))];

    y = [0 0 yMax yMax];

    patch(x,y,'k',...
        'FaceAlpha',0.25,...
        'EdgeColor','none');

end



%% Plot significant playback suppression windows

for i = 1:length(sigStartsSup)

    x = [playback_time(sigStartsSup(i)) ...
         playback_time(sigEndsSup(i)) ...
         playback_time(sigEndsSup(i)) ...
         playback_time(sigStartsSup(i))];

    y = [0 0 yMax yMax];

    patch(x,y,'b',...
        'FaceAlpha',0.25,...
        'EdgeColor','none');

end



%% Plot PSTHs

plot(combined_time,...
     smooth(combined_PSTH),...
     'k',...
     'LineWidth',2)



%% Plot thresholds

% baseline threshold
plot(baseline_time,...
     upperThresh_baseline,...
     'r--',...
     'LineWidth',1)


% playback thresholds
plot(playback_time,...
     upperThresh,...
     'r--',...
     'LineWidth',1)

plot(playback_time,...
     lowerThresh,...
     'b--',...
     'LineWidth',1)



xlabel('Time (ms)')
ylabel('Firing Rate (Hz)')


xlim([250 2000])

xline(pre_silence,...
      'k--',...
      'LineWidth',1.5)


title('Baseline + Playback PSTH')

box off
%% ==========================================================
% SAVE BASELINE WINDOWS
% ==========================================================

significant_windows{iteration,2}=sigStarts_baseline;
significant_windows{iteration,3}=sigEnds_baseline;


clear actualPSTH all_shuffled_PSTH shuffled_data shuffled_PSTH
clear actualPSTH_baseline all_shuffled_PSTH_baseline

clearvars -except significant_windows filelist iteration pathname
end

%% calculate proportion of responses:

%sum baseline, divide by 1000
%sum playback, divide by length of playback window:
%only calculated for non gabazine, muscimol cells:

all_names={};
relevant_cluster_filenames=significant_windows(:,1);
%remove pathname etc from this:
for i=1:length(relevant_cluster_filenames)
[~,name,~] = fileparts(char(relevant_cluster_filenames{i,1}));
age=name(7:8);
all_ages{i}=age;
all_names{i}=name;
end
cellwise_baseline_playback_age={};
for i=1:length(threshold_crossing_muscimol_30ms_spikecount(:,1))
    filename=threshold_crossing_muscimol_30ms_spikecount{i};
    %remove extra part from this:
    [~,name,~] = fileparts(char(filename));
    age_bird=name(7:8);
    %check where this file in the bigger list called all_names
    clear a idx
    [a,idx]=ismember(name,all_names);
    %baseline:
    relevant_row=significant_windows(idx,:);
    %baseline:
    baseline_starts=relevant_row{1,2};
    baseline_stops=relevant_row{1,3};
    summation_baseline=[];
    for j=1:length(baseline_starts)
        %sum all responses:
        summation_baseline(end+1)=baseline_stops(j)-baseline_starts(j);
    end
    %playback:
    playback_starts_exc=relevant_row{1,4};
    playback_stops_exc=relevant_row{1,5};
    playback_starts_sup=relevant_row{1,6};
    playback_stops_sup=relevant_row{1,7};
    
    summation_playback=[];
    for j=1:length(playback_starts_exc)
        %sum all responses:
        summation_playback(end+1)=playback_stops_exc(j)-playback_starts_exc(j);
    end
    
    for j=1:length(playback_starts_sup)
        %sum all responses:
        summation_playback(end+1)=playback_stops_sup(j)-playback_starts_sup(j);
    end
    
    total_baseline=sum(summation_baseline)/1000; %this would already be divided by 1
    %identify stim length in seconds for normalization:
    stim_length=length(slidingwindow_spike_number_muscimol_30ms{i,3});
    total_playback=sum(summation_playback)/stim_length;
    
    cellwise_baseline_playback_age{i,1}=name;
    cellwise_baseline_playback_age{i,2}=100*total_baseline;
    cellwise_baseline_playback_age{i,3}=100*total_playback;
    cellwise_baseline_playback_age{i,4}=age_bird;
    clear total_baseline total_playback
end


%scatter:
col=uisetcolor();
for i=1:length(cellwise_baseline_playback_age)
scatter(1,cell2mat(cellwise_baseline_playback_age(i,2)),100,col)
hold on
scatter(2,cell2mat(cellwise_baseline_playback_age(i,3)),100,col)
plot([1 2],[cell2mat(cellwise_baseline_playback_age(i,2)) cell2mat(cellwise_baseline_playback_age(i,3))],'Color',col)
end
xlim([0 3])
ylabel('%spiking responses')

 set(gcf, 'Renderer', 'painters');
 
 [p,h]=ranksum(cell2mat(cellwise_baseline_playback_age(:,2)),cell2mat(cellwise_baseline_playback_age(:,3)));
 
ages=str2num(cell2mat(cellwise_baseline_playback_age(:,4)));
[rho,pval]=corr(ages,cell2mat(cellwise_baseline_playback_age(:,3)));
scatter(ages,cell2mat(cellwise_baseline_playback_age(:,3)),50,col,"filled");
hold on
lsline
ylabel('proportion-spiking responses')
xlabel('age')
title('pval=0.0266,rho=-0.1300')


%%check if responses in gabazine dataset are because of hyperactivity:
%baseline control vs baseline gabazine

[p,h,stats]=ranksum(cell2mat(cellwise_baseline_playback_age_control(:,2)),cell2mat(cellwise_baseline_playback_age_gabazine(:,2)));

%scatter responses
baseline_control=cellwise_baseline_playback_age_control(:,2);
baseline_gaba=cellwise_baseline_playback_age_gabazine(:,2);

col=uisetcolor();
for i=1:length(baseline_control)
    a = 0.95;
b = 1.05;
r = (b-a).*rand(1,1) + 1;
scatter(r,cell2mat(baseline_control(i,1)),100,col,"filled",'MarkerFaceAlpha',0.5)
hold on
end
median_control=median(cell2mat(baseline_control));
hold on
line([0.95 1.05],[median_control median_control],'LineWidth',3)

col=uisetcolor();
for i=1:length(baseline_gaba)
    a = 0.95;
b = 1.05;
r = (b-a).*rand(1,1) + 2;
scatter(r,cell2mat(baseline_gaba(i,1)),100,col,"filled",'MarkerFaceAlpha',0.5)
hold on
end
median_gaba=median(cell2mat(baseline_gaba));
hold on
line([1.95 2.05],[median_gaba median_gaba],'LineWidth',3)

xlim([0.75 2.25])


ylabel('%Spiking response')
title('baseline control vs baseline gaba spiking pval=0.5938,ranksum')

%confidence interval:
% Define a function for the difference in medians
v1=cell2mat(baseline_gaba);
v2=cell2mat(green_not_copied_prop);
statFunc = @(v1, v2) median(v1) - median(v2);

% Set bootstrap parameters
numBootstraps = 1000;
alpha = 0.05; % For a 95% confidence interval

% Generate bootstrap resamples and compute medians for each group
boot_x = bootstrp(numBootstraps, @median, v2);
boot_y = bootstrp(numBootstraps, @median, v1);

% Calculate the difference in medians for each bootstrap sample
median_diff = boot_x - boot_y;

% Find the percentile-based confidence interval bounds
CI = prctile(median_diff, [100 * (alpha/2), 100 * (1 - alpha/2)]);

fprintf('95%% Confidence Interval for Difference in Medians: [%f, %f]\n', CI(1), CI(2));

% X & Y coordinates of the 4 corners in order
x_box = [0, 3, 3, 0];
y_box = [CI(1), CI(1), CI(2), CI(2)];

hold on
% Draw the shaded box
patch(x_box, y_box, [0.8 0.8 0.8], ... % Light gray color
      'EdgeColor', 'none', ...          % No border line
      'FaceAlpha', 0.4);                % 40% opacity (transparent)
  
  xlim([0.75 2.25])

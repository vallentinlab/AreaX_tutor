%% calculate overlap between epochs of significant subthreshold change and membrane potential
%epochs of significant membrane potential change

%% Load data %%
[pathname] = uigetdir('DIRECTORY FOR FILES');
eval(['cd ' pathname]);


filelist = dir('*.mat');

%use the name of pre-saved average membrane potential matrices for
%different datasets
for iteration=1:length(average_membrane_potential(:,1))
     filename = average_membrane_potential{iteration,1};
    load(filename)
  
%% subplot 1: spectrogram

figure(iteration)
hold on
subplot(10,1,1:2)
%    %title(fano_factor_23119_100ms_window_1{iteration,1})
  spectrogram((playback{1,2}),256,100,[],40000,'yaxis');
   
ylim([0.5 7.5]);
xlim([0.25 2])

colorbar off

myColorMap = jet; % Make a copy of jet.

% Assign black(all 0's) to black (the first row in myColorMap).
myColorMap(1, :) = [0 0 0];
colormap(myColorMap)
caxis([-45 0])

%song_envelope=smooth(abs(hilbert(playback{1,1})),50);

   h = gca;
   %h.XAxis.Visible = 'off';
   set(gca,'fontsize',5)
   hold on
   box off


%% sliding window membrane potential:

clear above_threshold start_above end_above below_threshold
subplot(10,1,3:5)
%each point of membrane potential is replaced by averaged value across all trials in a 30ms window 
%similar to cross-correlation

z_1=average_membrane_potential{iteration,2};
time=1000-750:1:1000;
plot(time,transpose(z_1),'r','LineWidth',1.5)
 hold on
 
%playback
z_2=average_membrane_potential{iteration,3};
%time_1=1001:1:1000+stim_length+1;
time_1=1000:1:1000+length(z_2)-1;
plot(time_1,transpose(z_2),'b','LineWidth',1.5)

%plotting mean and 3*std:

mean_baseline_30ms=mean(average_membrane_potential{iteration,2},'omitnan');
mean_std_plus_b=mean_baseline_30ms+3*std(average_membrane_potential{iteration,2},'omitnan');
mean_std_minus_b=mean_baseline_30ms-3*std(average_membrane_potential{iteration,2},'omitnan');
hold on
if ~(isnan(mean_std_plus_b)) && ~(isnan(mean_std_minus_b))
yline(mean_std_plus_b,'--r','LineWidth',1.25);
hold on
yline(mean_std_minus_b,'--r','LineWidth',1.25);
end


%plot response epochs according to avg membrane potential crossing the upper and lower bound
merged_avg_potential=[z_1 z_2];
upper_line=max(merged_avg_potential)+2.5;
% Identifaverage demean_data regions above the upper threshold
above_threshold = (merged_avg_potential >= mean_std_plus_b);
start_above = find(diff([0, above_threshold]) == 1); % Rising edge
end_above = find(diff([above_threshold, 0]) == -1);   % Falling edge

% Identifaverage_demean_data regions below the lower threshold
below_threshold = (merged_avg_potential <= mean_std_minus_b);
start_below = find(diff([0, below_threshold]) == 1); % Falling edge
end_below = find(diff([below_threshold, 0]) == -1);   % Rising edge

%upper_line is where I want these horizontal lines to appear
% clear upper_line
% upper_line=max(merged_data)+0.5;
clear t
t=[time time_1];
clear x_range
x_range_potential_all=[];
%x_range_below_potential_all={};


for i = 1:length(start_above)
    x_range_above_potential = t(start_above(i)):t(end_above(i)); 
    x_range_potential_all=[x_range_potential_all, round(x_range_above_potential)];
    plot(x_range_above_potential, upper_line * ones(size(x_range_above_potential)), 'g', 'LineWidth', 5);
    clear x_range_above_potential
end
hold on
for i = 1:length(start_below)
    x_range_below_potential = t(start_below(i)):t(end_below(i)); 
    x_range_potential_all=[x_range_potential_all, round(x_range_below_potential)];
    %rounding off the indices because sometimes the indices are 900.25 and
    %900 and they don't get detected since they are slighly shifted
    plot(x_range_below_potential, upper_line * ones(size(x_range_below_potential)), 'r', 'LineWidth', 5);
    clear x_range_below_potential
end
hold on
ylabel('sliding window membrane potential')

xline(1000,'k--','LineWidth',1.5)
box off
xlim([250 2000])


%% subplot 5: plot 30 ms subthreshold fano factor
%and detect response epochs according to where the correlation crosses the
%theresholds
subplot(10,1,6:8)
y_1=smooth(subthreshold_crosscorrelation{iteration,2});
time=1000-750:1:1000;
 plot(time,transpose(y_1),'r','LineWidth',1.5)
hold on 
%playback
y_2=smooth(subthreshold_crosscorrelation{iteration,3});
%time_1=1001:1:1000+stim_length+1;
 plot(time_1,transpose(y_2),'b','LineWidth',1.5)
% hold on 

% sliding window subthreshold crosscorrelation

mean_baseline_30ms=mean(subthreshold_crosscorrelation{iteration,2},'omitnan');
mean_std_plus_b=mean_baseline_30ms+3*std(subthreshold_crosscorrelation{iteration,2},'omitnan');
mean_std_minus_b=mean_baseline_30ms-3*std(subthreshold_crosscorrelation{iteration,2},'omitnan');
hold on
if ~(isnan(mean_std_plus_b)) && ~(isnan(mean_std_minus_b))
yline(mean_std_plus_b,'--r','LineWidth',1.25);
hold on
yline(mean_std_minus_b,'--r','LineWidth',1.25);
end

clear above_threshold start_above end_above
%plot response epochs according to avg membrane potential crossing the upper and lower bound
merged_data=[transpose(y_1) transpose(y_2)];
% Identifaverage_demean_data regions above the upper threshold
above_threshold = (merged_data >= mean_std_plus_b);
start_above = find(diff([0, above_threshold]) == 1); % Rising edge
end_above = find(diff([above_threshold, 0]) == -1);   % Falling edge

%upper_line is where I want these horizontal lines to appear
 clear upper_line
 upper_line=max(merged_data)+0.5;
clear t
t=[time time_1];
x_range_corr_all=[];
% Overlaaverage_demean_data green horizontal lines at average_demean_data = 6 for regions above the upper threshold
for i = 1:length(start_above)
    x_range_corr = t(start_above(i)):t(end_above(i)); 
    x_range_corr_all=[x_range_corr_all,round(x_range_corr)];
    plot(x_range_corr, upper_line * ones(size(x_range_corr)), 'b', 'LineWidth', 5);
    clear x_range_corr
end
hold on

%  ylim([-0.5 upper_line+0.25])
xline(1000,'k--','LineWidth',1.5)
box off
ylabel('response epoch corr sub')
xlim([250 2000])

%% detect simultaneous subthreshold crosscorrelation and average membrane potential
%check if these overlap with x_potential:
subplot(10,1,9:10)
upper_line=1;
a=intersect(x_range_corr_all(:),x_range_potential_all(:));
a=transpose(a);
diff_a = diff(a); 


split_idx = [0, find(diff_a > 1), numel(a)]; % Indices where continuity breaks
for i = 1:length(split_idx)-1
    segment = a(split_idx(i)+1 : split_idx(i+1)); % Extract continuous segment
    plot(segment, upper_line * ones(size(segment)), 'k','LineWidth',5);
    hold on
end

ylim([0 2])
xlim([250 2000])
%change the name of the matrix as you like
commonElements{iteration,1}=filename;
commonElements{iteration,2} = intersect(x_range_corr_all(:),x_range_potential_all(:));


clearvars -except filelist data_gabazine commonElements subthreshold_crosscorrelation average_membrane_potential average_membrane_potential_sliding_window_gabazine_30ms corr_subthreshold_sliding_window_gabazine_30ms

end


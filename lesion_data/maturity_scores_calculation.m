%%calculates maturity score of a song bout compared with all the other
%%bouts of the same song (stereotypy in renditions)

allscores=[];
fs=44100;
for i=1:size(padded_bouts,1) %these are the bouts of tutees as adults
[S,F,T] = spectrogram(padded_bouts(i,:), round(0.01*fs), round(0.009*fs), [], fs);
S = abs(S).^2; % power
idx = (F >= 500 & F <= 7500);
S = S(idx,:);
for t = 1:size(S,2)
    S(:,t) = S(:,t) / (norm(S(:,t)) + eps);
end
clear idx clear v
for j=i+1:size(padded_bouts,1)
    [S1,F,T] = spectrogram(padded_bouts(j,:), round(0.01*fs), round(0.009*fs), [], fs);
S1 = abs(S1).^2; % power
idx = (F >= 500 & F <= 7500);
S1 = S1(idx,:);
for t = 1:size(S1,2)
    S1(:,t) = S1(:,t) / (norm(S1(:,t)) + eps);
end
C = S' * S1;   % time1 × time2 matrix
lags = -(size(C,1)-1):(size(C,2)-1);
lag_corr = zeros(size(lags));

for k = 1:length(lags)
    lag = lags(k);
    
    if lag >= 0
        diag_vals = diag(C, lag);
    else
        diag_vals = diag(C, lag);
    end
    
    lag_corr(k) = mean(diag_vals);
end
score = max(lag_corr);
allscores(end+1)=score;
end
end
mean_score_self=mean(allscores); % average score 

clear S F T
%% with tutor:
%%calculates maturity score of a song bout compared with all the other
%%bouts of the tutor

allscores=[];
fs=44100;
for i=1:size(padded_bouts,1)
[S,F,T] = spectrogram(padded_bouts(i,:), round(0.01*fs), round(0.009*fs), [], fs);
S = abs(S).^2; % power
idx = (F >= 500 & F <= 7500);
S = S(idx,:);
for t = 1:size(S,2)
    S(:,t) = S(:,t) / (norm(S(:,t)) + eps);
end
clear idx clear v
for j=1:size(padded_bouts_tutor,1)
    [S1,F,T] = spectrogram(padded_bouts_tutor(j,:), round(0.01*fs), round(0.009*fs), [], fs);
S1 = abs(S1).^2; % power
idx = (F >= 500 & F <= 7500);
S1 = S1(idx,:);
for t = 1:size(S1,2)
    S1(:,t) = S1(:,t) / (norm(S1(:,t)) + eps);
end
C = S' * S1;   % time1 × time2 matrix
lags = -(size(C,1)-1):(size(C,2)-1);
lag_corr = zeros(size(lags));

for k = 1:length(lags)
    lag = lags(k);
    
    if lag >= 0
        diag_vals = diag(C, lag);
    else
        diag_vals = diag(C, lag);
    end
    
    lag_corr(k) = mean(diag_vals);
end
score = max(lag_corr);
allscores(end+1)=score;
end
end
mean_score_withtutor=mean(allscores);

clear S F T

%% tutor with self 
allscores=[];
fs=44100;
for i=1:size(padded_bouts_tutor,1) %these are the bouts of tutees as adults
[S,F,T] = spectrogram(padded_bouts_tutor(i,:), round(0.01*fs), round(0.009*fs), [], fs);
S = abs(S).^2; % power
idx = (F >= 500 & F <= 7500);
S = S(idx,:);
for t = 1:size(S,2)
    S(:,t) = S(:,t) / (norm(S(:,t)) + eps);
end
clear idx clear v
for j=i+1:size(padded_bouts_tutor,1)
    [S1,F,T] = spectrogram(padded_bouts_tutor(j,:), round(0.01*fs), round(0.009*fs), [], fs);
S1 = abs(S1).^2; % power
idx = (F >= 500 & F <= 7500);
S1 = S1(idx,:);
for t = 1:size(S1,2)
    S1(:,t) = S1(:,t) / (norm(S1(:,t)) + eps);
end
C = S' * S1;   % time1 × time2 matrix
lags = -(size(C,1)-1):(size(C,2)-1);
lag_corr = zeros(size(lags));

for k = 1:length(lags)
    lag = lags(k);
    
    if lag >= 0
        diag_vals = diag(C, lag);
    else
        diag_vals = diag(C, lag);
    end
    
    lag_corr(k) = mean(diag_vals);
end
score = max(lag_corr);
allscores(end+1)=score;
end
end
mean_score_tutorself=mean(allscores); % average score 

clear S F T

%%save all the data in a matrix and convert to table:

%save data in individual folders per bird
self_stereotypy_table = array2table(self_stereotypy, 'VariableNames', {'BirdName', 'age_lesion', 'self_similarity', 'tutor', 'tutor_self_sim'});
%% similarity to tutors song:
similarity_to_tutor = array2table(similarity_to_tutor, 'VariableNames', {'BirdName', 'age_lesion', 'similarity_to_tutor', 'tutor', 'tutor_self_sim'});


%plot scores (birds at 90 dph are control birds)
age_of_lesion=self_stereotypy_table.age_lesion;
bird_self_sim=self_stereotypy_table.self_similarity;
tutor_self_similarity=self_stereotypy_table.tutor_self_sim;
bird_names=self_stereotypy_table.BirdName;
bird_tutor_sim=similarity_to_tutor.similarity_tut;


age=[];
for i=1:8
    age(i)=similarity_to_tutor.age_lesion(i);
end

tutor_sim=[];
for i=1:8
    tutor_sim(i)=similarity_to_tutor.similarity_tut(i)./similarity_to_tutor.tutor_self_sim(i);
end

self_sim=[];
for i=1:8
    self_sim(i)=self_stereotypy_table.self_similarity(i);
end

%% lesion dataset:
maturity_scores_lesion(:,3)=tutor_sim.*self_sim;
maturity_scores_lesion(:,1)=bird_names(1:8);
maturity_scores_lesion(:,2)=age_of_lesion(1:8);


tutor_sim=[];
for i=9:13
    tutor_sim(end+1)=similarity_to_tutor.similarity_tut(i)./similarity_to_tutor.tutor_self_sim(i);
end

self_sim=[];
for i=9:13
    self_sim(end+1)=self_stereotypy_table.self_similarity(i);
end

maturity_scores_control(1:5,3)=tutor_sim.*self_sim;
maturity_scores_control(1:5,1)=bird_names(9:13);
maturity_scores_control(1:5,2)=age_of_lesion(9:13);


col=uisetcolor();
scatter(maturity_scores_lesion(:,2),maturity_scores_lesion(:,3),100,col,'filled')
hold on
lsline
[rho pval]= corr(maturity_scores_lesion(:,2),maturity_scores_lesion(:,3));
xlabel('Age at lesion')
ylabel('Maturity score at 90 dph')
box off
axis square
title('Pearson correlation, p=0.0304, rho=0.7549')

hold on
col=uisetcolor();
scatter(maturity_scores_control(:,2),maturity_scores_control(:,3),100,col)



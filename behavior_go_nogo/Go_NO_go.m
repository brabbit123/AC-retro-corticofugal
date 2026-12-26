% Read one 50-trial session and retain session, trial and event data.
[book,folder] = uigetfile({'*.xlsx;*.xls','Trial parameters'});
if isequal(book,0), return; end
parameter = xlsread(fullfile(folder,book));
assert(size(parameter,2)>=9 && size(parameter,1)==50,'Need 50 trial rows and column 9.');
index = parameter(:,9);
assert(sum(index==0)==25 && sum(index==1)==25,'Expected 25 trials per cue.');
[lvb,rawdir] = uigetfile('*.lvb','Lick recording for this session');
if isequal(lvb,0), return; end
fid = fopen(fullfile(rawdir,lvb),'rb','ieee-be');
assert(fid>=0,'Cannot read recording.');
raw_signal = fread(fid,inf,'single=>double');
fclose(fid);
assert(numel(raw_signal)==60000*numel(index),'Recording length does not match trial count.');
signal_array = reshape(raw_signal,60000,[]);
S = score_go_nogo(signal_array,index);
acc = S.Fraction_correct;
Hit = S.Hit; Miss = S.Miss;
FalseAlarm = S.FalseAlarm; CorrectReject = S.CorrectReject;
Hit_rate = S.Hit_rate; False_alarm_rate = S.False_alarm_rate;
DI = S.Discrimination_index;
mean_Go_lick = S.mean_Go_lick; mean_NoGo_lick = S.mean_NoGo_lick;
mean_lick_rate_go = S.Go_lick_rate; mean_lick_rate_nogo = S.NoGo_lick_rate;
session = struct2table(rmfield(S,{'events','trials','psth','time_ms'}));
disp(session);
[outname,outdir] = uiputfile('*.mat','Save this session (Cancel skips saving)',[lvb '_scored.mat']);
if ~isequal(outname,0)
    save(fullfile(outdir,outname),'S','session','book','lvb');
end
% Raster. Right-hand markers report accuracy within the scoring window.
figure('Color','w'); hold on
for j=1:numel(index)
    color=[0.85 0.325 0.098];
    if index(j)==1, color=[0 0.447 0.741]; end
    plot([0 0.3],[j j], 'Color',color);
    color=[0.8 0 0];
    if S.trials.Correct(j), color=[0 0.6 0]; end
    plot([3.55 3.68],[j j],'Color',color);
end
shown=S.events.CueTime_s>=0 & S.events.CueTime_s<=3.5;
plot(S.events.CueTime_s(shown),S.events.Trial(shown),'m.');
plot([0.5 0.5],[0 51],'b-');
xlim([0 3.7]); ylim([0 51]); xlabel('Time from cue onset (s)'); ylabel('Trial');
hold off
% Display PSTH and confidence bands separately from the scalar metrics.
time_axis=S.time_ms;
go_trials=find(index==1);
nogo_trials=find(index==0);
psth_go_all=S.psth(:,go_trials);
psth_nogo_all=S.psth(:,nogo_trials);
mean_go = mean(psth_go_all, 2);
mean_nogo = mean(psth_nogo_all, 2);
sem_go = std(psth_go_all, [], 2) / sqrt(length(go_trials));
sem_nogo = std(psth_nogo_all, [], 2) / sqrt(length(nogo_trials));
% 95% CI
ci_factor = 1.96;
ci_go_lower = max(mean_go - ci_factor * sem_go, 0);
ci_go_upper = mean_go + ci_factor * sem_go;
ci_nogo_lower = max(mean_nogo - ci_factor * sem_nogo, 0);
ci_nogo_upper = mean_nogo + ci_factor * sem_nogo;
window = hamming(3)';
window = window / sum(window); % Unit DC gain for the display only.
mean_go_smooth = filtfilt(window, 1, mean_go);
mean_nogo_smooth = filtfilt(window, 1, mean_nogo);
ci_go_lower_smooth = filtfilt(window, 1, ci_go_lower);
ci_go_upper_smooth = filtfilt(window, 1, ci_go_upper);
ci_nogo_lower_smooth = filtfilt(window, 1, ci_nogo_lower);
ci_nogo_upper_smooth = filtfilt(window, 1, ci_nogo_upper);
aspect_ratio = 2.1 / 1.85;
width = 840;
height = width / aspect_ratio;
scrsz = get(0, 'ScreenSize');
x_pos = (scrsz(3) - width) / 2;
y_pos = (scrsz(4) - height) / 2;
figure('Position', [x_pos, y_pos, width, height], 'Color', 'w');
hold on;
patch([time_axis; flip(time_axis)], ...
      [ci_go_upper_smooth; flip(ci_go_lower_smooth)], ...
      [0 0.4 1], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
patch([time_axis; flip(time_axis)], ...
      [ci_nogo_upper_smooth; flip(ci_nogo_lower_smooth)], ...
      [1 0.3 0.3], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
plot(time_axis, mean_go_smooth, 'Color', [0 0.4 1], 'LineWidth', 2);
plot(time_axis, mean_nogo_smooth, 'Color', [1 0.3 0.3], 'LineWidth', 2);
max_y = max(1, max([ci_go_upper_smooth; ci_nogo_upper_smooth]) * 1.1);
plot([300 300], [0, max_y], 'r--', 'LineWidth', 2);
plot([500 500], [0, max_y], 'r--', 'LineWidth', 2);
ax = gca;
xlim([0, 3500]);
ylim([0, max_y]);
y_ticks = linspace(0, max_y, 3);
ax.YTick = round(y_ticks, 1);
ax.XTick = [0, 1000, 2000, 3000];
ax.LineWidth = 2.0;
grid off;
title('');
xlabel('Time from cue onset (ms)');
ylabel('Lick rate (Hz)');
legend('off');
hold off;

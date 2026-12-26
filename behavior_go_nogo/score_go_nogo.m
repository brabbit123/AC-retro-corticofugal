function S = score_go_nogo(signal, index)
% One column per trial. First sample is 200 ms before acoustic onset.
% A crossing is timed at the first sample AFTER diff exceeds 1.5.
fs = 10000;
index = index(:);
n = numel(index);
assert(isnumeric(signal) && ismatrix(signal) && size(signal,2)==n && ...
    size(signal,1)==6*fs && all(isfinite(signal(:))), 'Expected finite 60000-by-N signal.');
assert(all(index==0 | index==1) && any(index==1) && any(index==0), ...
    'Column 9 must contain both Go (1) and No-Go (0) trials.');
go = index==1;
% diff has N-1 rows. Keep the trial column and avoid a flattened stride.
[row,trial] = find(diff(signal,1,1)>1.5);
samples = row - round(0.2*fs); % zero-based time of sample row+1
in = samples>=round(0.5*fs) & samples<=round(3.5*fs);
counts = accumarray(trial(in),ones(nnz(in),1),[n 1]);
lick = counts>0;
S.Hit = sum(go & lick);
S.Miss = sum(go & ~lick);
S.FalseAlarm = sum(~go & lick);
S.CorrectReject = sum(~go & ~lick);
S.Fraction_correct = (S.Hit+S.CorrectReject)/n;
S.Hit_rate = S.Hit/sum(go);
S.False_alarm_rate = S.FalseAlarm/sum(~go);
den = S.Hit_rate + S.False_alarm_rate;
S.Discrimination_index = NaN;
if den>0
    S.Discrimination_index = (S.Hit_rate-S.False_alarm_rate)/den;
end
S.mean_Go_lick = mean(counts(go));
S.mean_NoGo_lick = mean(counts(~go));
S.Go_lick_rate = S.mean_Go_lick/3;
S.NoGo_lick_rate = S.mean_NoGo_lick/3;
S.trials = table((1:n)',index,counts,lick,go==lick,...
    'VariableNames',{'Trial','Go','Licks','Response','Correct'});
S.events = table(trial,samples/fs,in,'VariableNames',{'Trial','CueTime_s','Scored'});
% Display all post-cue licks through 3.5 s, including the delay.
% The last bin includes its right edge. Scalar rates use the counts above.
shown = samples>=0 & samples<=round(3.5*fs);
bins = min(35,1+floor(samples(shown)/(fs/10)));
S.psth = accumarray([bins,trial(shown)],ones(nnz(shown),1),[35 n])/0.1;
S.time_ms = (0:100:3400)';
end

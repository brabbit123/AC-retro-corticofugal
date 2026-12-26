function test_behavior()
% Synthetic boundary and trial-assignment tests. No experimental values.
X=zeros(60000,50);
X([7000 7004 7010 37001],1)=2; % 0.4999, 0.5003, 0.5009, 3.5 s
X([7001 37002],2)=2;           % 0.5 and 3.5001 s
X(6999,49)=2;
X(37001,50)=2;
S=score_go_nogo(X,mod(1:50,2));
assert(isequal(S.trials.Licks([1 2 49 50]),[3;1;0;1]));
assert(S.Hit==1 && S.Miss==24 && S.FalseAlarm==2 && S.CorrectReject==23);
assert(abs(S.Go_lick_rate-3/75)<1e-12 && abs(S.NoGo_lick_rate-2/75)<1e-12);
assert(abs(S.Fraction_correct-24/50)<1e-12 && abs(S.Discrimination_index+1/3)<1e-12);
assert(S.psth(6,1)==20 && S.psth(end,50)==10);
Q=score_go_nogo(zeros(60000,2),[1 0]);
assert(Q.Hit==0 && Q.FalseAlarm==0 && Q.Fraction_correct==0.5 && isnan(Q.Discrimination_index));
[w,p,n]=exact_signed_rank([0 0 0],[0 0 0]); assert(w==0 && p==1 && n==0);
[w,p,n]=exact_signed_rank(1:8,zeros(1,8)); assert(w==0 && p==2/256 && n==8);
[w,p,n]=exact_signed_rank([0 1 1 2],[0 2 0 4]);assert(w==1.5 && p==0.75 && n==3);
disp('Boundary, event, empty-session and rank tests passed');
end

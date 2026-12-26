function [W,p,nEff] = exact_signed_rank(x,y)
% Exact two-sided Wilcoxon signed-rank test with average ranks for ties.
% The paired difference must have a symmetric null distribution.
assert(isvector(x) && isvector(y) && numel(x)==numel(y));
d = x(:)-y(:);
assert(all(isfinite(d)), 'Paired inputs must be finite.');
% Remove numerical noise from subtracting rates represented as doubles.
d = round(d,12);
d = d(d~=0);
nEff = numel(d);
if nEff==0, W=0; p=1; return; end
% Twice the midrank makes every subset sum an integer.
r = round(2*tiedrank(abs(d)));
w2 = min(sum(r(d>0)),sum(r(d<0)));
W = w2/2;
% Compute the exact lower tail of the distribution under sign flips.
mass = zeros(1,w2+1); mass(1)=1;
for j=1:nEff
    step=r(j);
    mass=(mass+[zeros(1,min(step,w2+1)) mass(1:max(0,w2+1-step))])/2;
end
p=min(1,2*sum(mass));
end

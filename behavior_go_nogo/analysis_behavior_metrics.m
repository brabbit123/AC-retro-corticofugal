function R = analysis_behavior_metrics(source,outdir,makePlots)
% Run without arguments to select a workbook, or supply a long table.
% Pairs by mouse and pathway. Published Sfig3 rows are assumed paired.
if nargin<1
    [file,path]=uigetfile('*.xlsx','Select Supplementary Data or a long table');
    if isequal(file,0), R=table(); return; end
    source=fullfile(path,file);
end
if nargin<2, outdir=fullfile(pwd,'Statistics_AllMetrics'); end
if nargin<3, makePlots=true; end
results=cell(0,11);
if istable(source)
    T=source;
else
    [~,sheets]=xlsfinfo(source);
    if any(strcmp(sheets,'Sfig3'))
        % Explicit adapter for the submitted workbook. Use H and FA to
        % avoid rounding d-prime, DI and criterion before ranking.
        for group=1:2
            names={'TS','IC'}; ranges={'B3:U10','B18:U25'};
            a=xlsread(source,'Sfig3',ranges{group});
            assert(isequal(size(a),[8 20]),'Unexpected Sfig3 layout.');
            runGroup(names{group},a(:,[1 4 7 10]),a(:,[2 5 8 11]));
        end
        if any(strcmp(sheets,'Fig7'))
            % These are percentages, stored independently of Sfig3.
            regs={'E4:F11','G4:H9','J3:K10'}; names7={'TS','TS_GFP','IC'};
            for k=1:3
                a=xlsread(source,'Fig7',regs{k})/100;
                assert(size(a,2)==2 && size(a,1)==8-2*(k==2) && all(a(:)>=0 & a(:)<=1));
                comparePair(names7{k},'Fraction_correct',a(:,1),a(:,2));
            end
        end
        T=[];
    else
        T=readtable(source);
    end
end
if istable(T)
    vars={'Go_lick_rate','NoGo_lick_rate','Hit_rate','False_alarm_rate'};
    assert(height(T)>0 && all(ismember([{'Pathway','Mouse','Treatment'} vars],T.Properties.VariableNames)),...
        'Missing rows or required columns. See README.');
    pathID=string(T.Pathway); mouseID=string(T.Mouse);
    cond=lower(strtrim(string(T.Treatment)));
    ctrl=ismember(cond,["control","saline"]); inhib=ismember(cond,["inhibition","cno"]);
    assert(all(ctrl|inhib) && ~any(ismissing(T.Mouse)) && ~any(ismissing(T.Pathway)) && ...
        all(strlength(strtrim(mouseID))>0 & strlength(strtrim(pathID))>0),'Check mouse IDs, pathways or treatments.');
    groups=unique(pathID);
    data=T{:,vars};
    assert(all(isfinite(data(:))) && all(data(:)>=0) && all(all(data(:,3:4)<=1)),'Invalid session values.');
    for k=1:numel(groups)
        idx=pathID==groups(k);
        ids=unique(mouseID(idx));
        x=zeros(numel(ids),4); y=x;
        perMouse=zeros(numel(ids),1);
        for j=1:numel(ids)
            use=idx & mouseID==ids(j);
            n=sum(use & ctrl); perMouse(j)=n;
            assert(n==sum(use & inhib) && ismember(n,[1,3]),...
                'Need one summary or three session rows per mouse and condition.');
            if n==3 && ismember('Session',T.Properties.VariableNames)
                assert(numel(unique(T.Session(use & ctrl)))==3 && numel(unique(T.Session(use & inhib)))==3 ...
                    && ~any(ismissing(T.Session(use))),'Missing or duplicate session ID.');
            end
            x(j,:)=mean(data(use & ctrl,:),1); y(j,:)=mean(data(use & inhib,:),1);
        end
        assert(all(perMouse==perMouse(1)),'Do not mix session and summary rows.');
        runGroup(char(groups(k)),x,y);
        % Equal numbers of Go and No-Go trials are required here.
        comparePair(char(groups(k)),'Fraction_correct',(1+x(:,3)-x(:,4))/2,(1+y(:,3)-y(:,4))/2);
    end
end
R=cell2table(results,'VariableNames',{'Pathway','Metric','N','Mean_Control','SEM_Control',...
    'Mean_Inhibition','SEM_Inhibition','N_nonzero','W','p_value','Significant'});
if ~isempty(outdir)
    if ~exist(outdir,'dir'), mkdir(outdir); end
    writetable(R,fullfile(outdir,'Paired_stats_Wilcoxon.csv'));
end
disp(R);
    function runGroup(label,A,B)
        A=derived(A); B=derived(B);
        metrics={'Go_lick_rate','NoGo_lick_rate','Hit_rate','False_alarm_rate',...
                 'Discrimination_index','d_prime','criterion'};
        for m=1:7
            comparePair(label,metrics{m},A(:,m),B(:,m));
        end
    end
    function comparePair(label,metric,L,H)
        N=numel(L); assert(N>=2 && N==numel(H),'Need at least two complete pairs.');
        [W,p,ne]=exact_signed_rank(L,H);
        mu=[mean(L) mean(H)]; se=[std(L) std(H)]/sqrt(N);
        results(end+1,:)={label,metric,N,mu(1),se(1),mu(2),se(2),ne,W,p,p<0.05};
        if makePlots && ~isempty(outdir)
            if ~exist(outdir,'dir'), mkdir(outdir); end
            f=figure('Visible','off','Color','w');
            plot([1 2],[L H]','-o','Color',[0.66 0.66 0.66]); hold on
            errorbar([1 2],mu,se,'ko','LineWidth',1.5);
            set(gca,'XTick',[1 2],'XTickLabel',{'Saline','CNO'}); xlim([0.5 2.5]);
            ylabel(metric,'Interpreter','none');
            title(sprintf('%s  Wilcoxon W=%g, P=%.6g',label,W,p),'Interpreter','none');
            saveas(f,fullfile(outdir,[matlab.lang.makeValidName(label) '_' metric '.png'])); close(f);
        end
    end
end

function A=derived(A)
assert(all(isfinite(A(:))) && all(A(:)>=0) && all(all(A(:,3:4)<=1)),'Check rates.');
h=A(:,3); f=A(:,4);
assert(all(h+f>0),'DI is undefined for zero hit and false-alarm rates. Check affected mice.');
zh=norminv(min(max(h,0.001),0.999)); zf=norminv(min(max(f,0.001),0.999));
A=[A (h-f)./(h+f) zh-zf -0.5*(zh+zf)];
end

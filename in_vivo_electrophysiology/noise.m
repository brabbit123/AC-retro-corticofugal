% ========== 批量处理（Latency 基于 70 dB 试次；刺激开始时间 1000 采样点） ==========
clear; close all;

% -------------------- 用户可调参数 --------------------
sigma = 2;                  % 高斯平滑核标准差（ms）
threshold_z = 3;            % Z-score 阈值
min_duration = 3;           % 持续时长（ms）
stim_onset_sample = 500;   % 刺激开始采样点（10 kHz → 100 ms）
target_dB = 70;             % 用于 latency 计算的强度（dB）
% -----------------------------------------------------

% 1. 选择文件夹
inputFolder = uigetdir(pwd,"I:\AC retro 文章\review_data\in vivo regulation\sc ts");
if inputFolder == 0
    error('未选择文件夹');
end
filePattern = '*.lvb';
fileList = dir(fullfile(inputFolder, filePattern));
if isempty(fileList)
    error('文件夹中没有 .lvb 文件');
end
outputFolder = fullfile(inputFolder, 'BatchResults');
if ~exist(outputFolder, 'dir'), mkdir(outputFolder); end

numCols = 2 + 9 + 9 + 5;
summary = cell(length(fileList), numCols);

% ---------- 预先确定 target_dB 在排序后数据中的组索引 ----------
% 原始 index: [40,10,70,80,60,30,20,50,0]
% sortrows 后按 dB 升序: [0,10,20,30,40,50,60,70,80]
orig_dB_order = [40,10,70,80,60,30,20,50,0];
sorted_dB     = sort(orig_dB_order);
target_idx    = find(sorted_dB == target_dB, 1);
if isempty(target_idx)
    error('目标强度 %d dB 不在 index 列表中', target_dB);
end
fprintf('目标强度 %d dB 在排序后位于第 %d 组（共 9 组）\n', target_dB, target_idx);

for fIdx = 1:length(fileList)
    fileName = fileList(fIdx).name;
    filePath = fullfile(inputFolder, fileName);
    fprintf('正在处理：%s (%d/%d)\n', fileName, fIdx, length(fileList));
    
    % ---------- 数据加载 ----------
    N = 8000;
    fid = fopen(filePath, 'r', 'b');
    if fid == -1
        warning('无法打开文件 %s，跳过', fileName);
        summary{fIdx,1} = fileName;
        summary{fIdx,2} = '打开失败';
        continue;
    end
    data = fread(fid, [N, inf], 'single', 'b');
    fclose(fid);
    data = -data;
    
    % ---------- 维度检查与截断 ----------
    [rows, cols] = size(data);
    numIntensities = 9;
    if rows ~= N
        warning('文件 %s 的行数 (%d) 不等于 %d，跳过', fileName, rows, N);
        summary{fIdx,1} = fileName;
        summary{fIdx,2} = '行数不匹配';
        continue;
    end
    usableCols = floor(cols / numIntensities) * numIntensities;
    if usableCols == 0
        warning('文件 %s 的列数 (%d) 不足 %d 列，跳过', fileName, cols, numIntensities);
        summary{fIdx,1} = fileName;
        summary{fIdx,2} = '列数不足';
        continue;
    end
    if usableCols < cols
        fprintf('  文件列数 %d，截取前 %d 列（%d 的整数倍）进行处理\n', cols, usableCols, numIntensities);
        data = data(:, 1:usableCols);
    end
    rep = usableCols / numIntensities;
    
    try
        % ---------- 原数据处理 ----------
        index=[40;10;70;80;60;30;20;50;0];
        a=index;
        rep = fix(size(data,2)/length(index));
        data(N,rep*length(a))=0;
        for i=1:(rep-1), a=[a;index]; end
        index=a; index=index';
        
        fmaxd=20; fs=10000;
        fmaxn=fmaxd/(fs/2);
        [b,a]=butter(1,fmaxn,'low');
        
        threshold=0.02;
        dat1=[index;data];
        dat2=dat1';
        dat3=sortrows(dat2);
        data=dat3(:,2:end)';             % 排序后: [0,10,20,30,40,50,60,70,80] dB
        for i=1:length(index)
            signal_d = filtfilt(b,a,data(:,i));
            dataa(:,i) = data(:,i)-signal_d;
        end
        
        [cellpks1,spiketime1] = findpeaks(dataa(:),'minpeakheight',threshold,'minpeakdistance',20);
        time_fix=fix(spiketime1/N)+1;    % 1 .. rep*9
        time_mod=mod(spiketime1,N);      % 0 .. N-1
        
        % ---------- 全部强度的 PSTH（用于统计汇总） ----------
        psth = hist(time_mod, 1:10:N);
        H = histc(time_mod/10, 1:1:800);
        Spontaneous = mean(psth(1:800))/9*1000/rep;
        Std = std(psth(1:50));
        HistThreshold = mean(psth(1:50)) + 3*Std;
        
        % ---------- 仅用 target_dB（70 dB）试次算 Latency ----------
        % 70 dB 组对应 time_fix ∈ [rep*(target_idx-1)+1, rep*target_idx]
        y_target = find(time_fix >= rep*(target_idx-1)+1 & time_fix <= rep*target_idx);
        time_mod_target = time_mod(y_target);
        
        % 用 70 dB 试次构建 PSTH（bin = 1 ms）
        psth_target = hist(time_mod_target, 1:10:N);
        
        % 刺激开始对应的 bin（1000/10 = 100）
        stim_onset_bin = ceil(stim_onset_sample / 10);
        
        % 高斯平滑（仅用于 latency 判定）
        kernel = gausswin(round(6*sigma)+1, sigma/round(6*sigma));
        kernel = kernel / sum(kernel);
        smoothed_target = conv(psth_target, kernel, 'same');
        
        % 基线：刺激前 50 ms（bin 50~99）
        base_bins = max(1, stim_onset_bin - 50) : (stim_onset_bin - 1);
        base_mean = mean(smoothed_target(base_bins));
        base_std  = std(smoothed_target(base_bins));
        if base_std == 0, base_std = eps; end
        zscore = (smoothed_target - base_mean) / base_std;
        
        % 在刺激后搜索连续超过阈值且持续 >= min_duration 的第一个区域
        above = zscore > threshold_z;
        in_run = false;
        start_pos = [];
        latency_idx = [];
        for t = stim_onset_bin : length(above)
            if above(t)
                if ~in_run
                    in_run = true;
                    start_pos = t;
                end
            else
                if in_run
                    in_run = false;
                    if (t - start_pos) >= min_duration
                        latency_idx = start_pos;
                        break;
                    end
                end
            end
        end
        if in_run && (length(above) - start_pos + 1) >= min_duration
            latency_idx = start_pos;
        end
        
        if isempty(latency_idx)
            Latency_ms = NaN;
        else
            % 相对刺激起点（stim_onset_bin=100）的毫秒数
            Latency_ms = (latency_idx - stim_onset_bin) + 1;
        end
        
        % ---------- 后续统计（全部强度） ----------
        START=100; END=190;
        EKFR = mean(psth(START:END))/9*1000/rep;
        
        ev_fr = zeros(1,9); sp_fr = zeros(1,9);
        for i = 1:9
            y = find(time_fix>(rep*(i-1)+1) & time_fix<(rep*i));
            if ~isempty(y)
                time_db = time_mod(y);
                spi_nu_ev = length(find(time_db>START*10 & time_db<END*10));
                ev_fr(i) = spi_nu_ev/(END-START)*1000/rep;
                spi_nu_sp = length(find(time_db>1*10 & time_db<50*10));
                sp_fr(i) = spi_nu_sp/50*1000/rep;
            end
        end
        
        % ---------- Raster（Latency 红线只标在 70 dB 区间） ----------
        scrsz = get(0,'ScreenSize');
        figure('Position',[1 scrsz(4)/4 scrsz(3)/4 scrsz(4)/4]);
        scatter(time_mod, time_fix, 10, 'k', 'filled');
        hold on;
        if ~isnan(Latency_ms)
            latency_sample = (stim_onset_bin + Latency_ms - 2) * 10 + 1;
            y_lo = rep*(target_idx-1);
            y_hi = rep*target_idx;
            line([latency_sample latency_sample], [y_lo y_hi], ...
                 'Color','r','LineWidth',2,'LineStyle','--');
        end
        hold off;
        set(gca,'ytick',0:rep:(rep*9));
        set(gca,'xtick',0:1000:N);
        set(gca,'YTickLabel',[0:rep:(rep*9)]);
        set(gca,'XTickLabel',[0:1000:N]);
        ylabel('intensity(dB)');
        title(['noise intensity - ' fileName ' (latency from ' num2str(target_dB) ' dB)']);
        axis([0 N 0 rep*9]);
        saveas(gcf, fullfile(outputFolder, [fileName(1:end-4) '_raster.png']));
        close(gcf);
        
        % ---------- PSTH 图（叠加 70 dB 的 PSTH） ----------
        figure('Position',[1 scrsz(4)/4 scrsz(3)/4 scrsz(4)/4]);
        plot(smooth(psth), 'r'); hold on;
        plot(psth, 'b');
        plot(psth_target, 'Color',[0.5 0.5 0.5], 'LineWidth', 1);  % 70 dB
        xline(stim_onset_bin, 'k--', 'StimOnset');
        if ~isnan(HistThreshold)
            xl = xlim;
            line(xl, [HistThreshold HistThreshold], 'Color', 'g', ...
                 'LineStyle', '--', 'LineWidth', 1.5);
            text(xl(2)*0.95, HistThreshold, 'Threshold', 'Color', 'g', ...
                 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
        end
        xlabel('Bin (1 bin = 1 ms)');
        ylabel('Spike count');
        title(['PSTH - ' fileName]);
        legend('Smoothed (all)', 'Raw (all)', [num2str(target_dB) ' dB raw'], ...
               'StimOnset', 'Location', 'best');
        saveas(gcf, fullfile(outputFolder, [fileName(1:end-4) '_psth.png']));
        close(gcf);
        
        % ---------- 汇总 ----------
        summary{fIdx,1} = fileName;
        summary{fIdx,2} = '成功';
        colOffset = 2;
        for i = 1:9, summary{fIdx, colOffset+i} = ev_fr(i); end
        colOffset = 2+9;
        for i = 1:9, summary{fIdx, colOffset+i} = sp_fr(i); end
        colOffset = 2+9+9;
        summary{fIdx, colOffset+1} = Spontaneous;
        summary{fIdx, colOffset+2} = Latency_ms;   % 基于 70 dB
        summary{fIdx, colOffset+3} = EKFR;
        summary{fIdx, colOffset+4} = Std;
        summary{fIdx, colOffset+5} = HistThreshold;
        
        clear data dataa dat1 dat2 dat3 cellpks1 spiketime1 ...
              time_fix time_mod psth ev_fr sp_fr ...
              psth_target smoothed_target time_mod_target y_target
        
    catch ME
        warning('处理文件 %s 时发生错误：%s，跳过此文件', fileName, ME.message);
        summary{fIdx,1} = fileName;
        summary{fIdx,2} = ['错误: ' ME.message];
        continue;
    end
end

% ========== 保存汇总 ==========
validIdx = ~cellfun(@isempty, summary(:,1));
if any(validIdx)
    dB_values = [40,10,70,80,60,30,20,50,0];
    evCols = cellfun(@(x) sprintf('EvFR_%ddB', x), num2cell(dB_values), 'UniformOutput', false);
    spCols = cellfun(@(x) sprintf('SpFR_%ddB', x), num2cell(dB_values), 'UniformOutput', false);
    varNames = [{'FileName','Status'}, evCols, spCols, ...
                {'Spontaneous','Latency_ms','EKFR','Std','HistThreshold'}];
    T = cell2table(summary(validIdx,:), 'VariableNames', varNames);
    writetable(T, fullfile(outputFolder, 'Summary.xlsx'));
    fprintf('汇总表已保存至：%s\n', fullfile(outputFolder, 'Summary.xlsx'));
else
    fprintf('没有成功处理任何文件，未生成汇总表。\n');
end
fprintf('所有文件处理完毕，结果保存在：%s\n', outputFolder);
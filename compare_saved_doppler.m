function [rmse, out] = compare_saved_doppler(mat1, mat2, name1, name2, remove_bias, t_start, t_end)
% Taibin Liu 2025.9.3
%
% compare_saved_doppler 叠加两份 plotdata 的 Doppler，并在“指定时间窗”内计算差值与RMSE。
% 当 remove_bias=true 时，会先估计并移除“固定频偏”（常数项）。
% 用法示例：
%   % 1) 不指定窗口（自动取两序列的重叠区间）
%   rmse = compare_saved_doppler('A.mat','B.mat','方案A','方案B', true);
%
%   % 2) 指定窗口 [30, 90] 秒
%   rmse = compare_saved_doppler('A.mat','B.mat','方案A','方案B', true, 30, 90);
%
%   % 3) 也可把第6个参数直接写成 [t_start t_end]
%   rmse = compare_saved_doppler('A.mat','B.mat','方案A','方案B', true, [30 90]);

    if nargin < 3 || isempty(name1), name1 = 'Run 1'; end
    if nargin < 4 || isempty(name2), name2 = 'Run 2'; end
    if nargin < 5 || isempty(remove_bias), remove_bias = true; end

    % ------- 读取数据 -------
    S1 = load(mat1,'plotdata'); pd1 = S1.plotdata;
    S2 = load(mat2,'plotdata'); pd2 = S2.plotdata;
    t1 = pd1.t_s(:); d1 = pd1.dopp_Hz(:);
    t2 = pd2.t_s(:); d2 = pd2.dopp_Hz(:);
    v1 = isfinite(t1) & isfinite(d1); t1 = t1(v1); d1 = d1(v1);
    v2 = isfinite(t2) & isfinite(d2); t2 = t2(v2); d2 = d2(v2);

    % ------- 处理时间窗参数 -------
    % 允许第6参为 [t_start t_end]，或分别传第6/7参
    if nargin >= 6 && ~isempty(t_start)
        if isvector(t_start) && numel(t_start)==2
            t_end   = t_start(2);
            t_start = t_start(1);
        elseif nargin < 7 || isempty(t_end)
            error('请同时提供 t_start 与 t_end，或将第6个参数写为 [t_start t_end]。');
        end
    else
        t_start = -inf;  % 默认用全重叠区间
        t_end   = +inf;
    end

    % ------- 计算与限制重叠区间 -------
    overlap_min = max([min(t1), min(t2), t_start]);
    overlap_max = min([max(t1), max(t2), t_end]);
    assert(overlap_max > overlap_min, '所选时间窗与数据重叠为空。');

    % 采用较粗的共同步长（不外推）
    dt1 = median(diff(t1)); dt2 = median(diff(t2));
    dt  = max([dt1, dt2]); 
    if ~isfinite(dt) || dt<=0, dt = 1e-3; end

    t = (overlap_min : dt : overlap_max).';
    if numel(t)<2  % 极端情况下保护
        t = [overlap_min; overlap_max];
    end

    % ------- 插值到共同时间轴（不外推）-------
    d1i = interp1(t1, d1, t, 'linear');
    d2i = interp1(t2, d2, t, 'linear');

    % ------- 去固定频偏（可选）并计算差值 -------
    rawDiff = d1i - d2i;
    bias = median(rawDiff, 'omitnan');

    if remove_bias
        d2_plot = d2i + bias;            % 对齐到 d1i
        diffHz  = d1i - d2_plot;         % 已去偏
        titleTag = sprintf('(window=%d–%d s)',overlap_min, overlap_max);
    else
        d2_plot = d2i;                    % 原始
        diffHz  = d1i - d2i;              % 原始差
        titleTag = sprintf('(window=%d–%d s)', overlap_min, overlap_max);
    end

    % ------- RMSE -------
    rmse = sqrt(mean(diffHz.^2, 'omitnan'));

    % ------- 作图 -------
    figure('Color','w','Name','Doppler Overlay & Difference (Windowed)');
    subplot(2,1,1);
    plot(t, d1i, 'LineWidth', 1.1); hold on;
    plot(t, d2_plot, 'LineWidth', 1.1);
    grid on; hold off;
    xlim([overlap_min, overlap_max]);
    ylabel('Doppler (Hz)');
    title(sprintf('Doppler — %s vs %s %s', name1, name2));
    legend(name1, name2, 'Location','best');

    subplot(2,1,2);
    plot(t, diffHz, 'LineWidth', 1.1); grid on; hold on; 
    yline(0,'k:'); hold off;
    xlim([overlap_min, overlap_max]);
    xlabel('Time (s)'); ylabel([name1 ' - ' name2 ' (Hz)']);
    title(sprintf('RMSE = %.3f Hz', rmse));

    % ------- 可选输出 -------
    if nargout > 1
        out = struct( ...
            't', t, 'd1i', d1i, 'd2i', d2i, ...
            'd2_plot', d2_plot, 'diffHz', diffHz, ...
            'bias_Hz', bias, ...
            'window_s', [overlap_min, overlap_max], ...
            'dt_s', dt ...
        );
    end
end

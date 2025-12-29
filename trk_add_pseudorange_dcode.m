function trk = trk_add_pseudorange_dcode(trk, varargin)
% Taibin Liu 2025.9.3
%
% 利用码环 NCO 输出的 dcode（chips/sample）来计算伪距及伪距误差。

% ------------ 参数解析 ------------
p = inputParser;
addParameter(p,'Fs',[],@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'Fc_code',1.023e6,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'tow0_s',0,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'rx_time0_s',0,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'kCode',0,@(x)isnumeric(x)&&isscalar(x));   % chips/sample^2
addParameter(p,'BaseStep_ms',1000,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'SaveMat','',@(s)ischar(s)||isstring(s));
addParameter(p,'SaveCsv','',@(s)ischar(s)||isstring(s));
addParameter(p,'WinSec',[],@(v)isnumeric(v)&&isempty(v) || (numel(v)==2 && v(1)<v(2)));
addParameter(p,'UseWindowOnly',false,@(x)islogical(x)||ismember(x,[0 1]));
addParameter(p,'TDiffPerErr',10,@(x)isnumeric(x)&&isscalar(x)&&x>=3);
addParameter(p,'ErrStride',1,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
parse(p,varargin{:});

Fs          = p.Results.Fs;
Fc_code     = p.Results.Fc_code;
tow0_s      = p.Results.tow0_s;
rx0_s       = p.Results.rx_time0_s;
kCode       = p.Results.kCode;
BaseStep_ms = p.Results.BaseStep_ms;
saveMat     = char(p.Results.SaveMat);
WinSec      = p.Results.WinSec;
UseWinOnly  = logical(p.Results.UseWindowOnly);
winN        = round(p.Results.TDiffPerErr);
stride      = round(p.Results.ErrStride);

% ------------ 基本检查 ------------
if isempty(Fs), error('请提供 Fs（采样率）。'); end
if winN < 3, error('TDiffPerErr(窗口长度) 需 >= 3。'); end
if stride < 1, error('ErrStride(步长) 需 >= 1。'); end

% ========== 1) 从 trk 中取出 dcode（chips/sample） ==========
if isfield(trk,'dcode') && ~isempty(trk.dcode)
    dcode_ms = trk.dcode(:);                 % 推荐：跟踪时已经存好的 dcode
elseif isfield(trk,'code_rate') && ~isempty(trk.code_rate)
    dcode_ms = trk.code_rate(:) / Fs;        % chips/sample
else
    error('trk 中既没有 dcode 也没有 code_rate，无法用码步进计算发射时间。');
end

Nms    = numel(dcode_ms);                    % ms 数
Ns_1ms = round(Fs/1000);                     % 每 ms 采样点数

% ========== 2) 每 1 ms 内走过的码片数 ==========
% 跟踪里每 ms 更新相位：phi_code_chip += dcode*Ns_1ms + kCode*Ns_1ms^2
delta_chips_ms = dcode_ms * Ns_1ms + kCode * (Ns_1ms^2);  % [chips/ms]

% ========== 3) 按 BaseStep_ms 分段累加（例如 1000 ms = 1 s） ==========
step_ms = max(1, round(BaseStep_ms));        % 每一段包含多少个 1ms
Nblk    = floor(Nms / step_ms);              % 完整段数

if Nblk < 4
    error('按 BaseStep_ms=%.1f ms 分段后只有 %d 段，<4，无法做三差。', ...
          BaseStep_ms, Nblk);
end

% 只取能完整分段的前 Nblk*step_ms 个 ms
delta_chips_ms = delta_chips_ms(1:Nblk*step_ms);

% 重排为 [step_ms × Nblk]，对每列求和 → 每段走过的码片 ΔN_blk
delta_chips_ms_reshaped = reshape(delta_chips_ms, step_ms, Nblk);
delta_chips_blk = sum(delta_chips_ms_reshaped, 1).';    % [Nblk×1] chips/段

% 从起点开始累加：段边界处总码片数
N_chips_blk = cumsum(delta_chips_blk);       % [Nblk×1] chips

% ========== 4) 段边界处的 t_rx 与 t_tx ==========
% 段号 k=1 对应 [0, step_ms] 这段，t_rx 取段末：rx0_s + k*step_ms*1e-3
t_rx_blk = rx0_s + (1:Nblk).' * (step_ms * 1e-3);   % [s]

% 发射时间：t_tx = tow0_s + N_chips_blk/Fc_code
tau_tx_blk = N_chips_blk / Fc_code;                 % 相对起点发射时间偏移 [s]
t_tx_blk   = tow0_s + tau_tx_blk;                   % 绝对发射时刻 [s]

% ========== 5) 段级伪距观测 ==========
c_light = 3e8;                                % m/s
rho_blk = c_light * (t_rx_blk - t_tx_blk);          % [m]

% ========== 6) 时间窗口（在“段级”时间轴上） ==========
hasWin = ~isempty(WinSec);
if hasWin
    t1 = WinSec(1); t2 = WinSec(2);
    idx_win = (t_rx_blk >= t1) & (t_rx_blk <= t2);
    if nnz(idx_win) < 4
        warning('指定窗口 [%.3f, %.3f] s 在降采样后只有 %d 个点(<4)，退回用全段。', ...
            t1, t2, nnz(idx_win));
        hasWin = false;
    end
end

if hasWin
    t_rx_use = t_rx_blk(idx_win);
    t_tx_use = t_tx_blk(idx_win);
    rho_use  = rho_blk(idx_win);
else
    t_rx_use = t_rx_blk;
    t_tx_use = t_tx_blk;
    rho_use  = rho_blk;
end

% ========== 7) 一/二/三差 + 三差法伪距噪声（在段级上） ==========
d1 = diff(rho_use);
d2 = diff(d1);
d3 = diff(d2);
Nr = numel(d3) + 1;                           % 伪距样本数 N_ρ

sigma_global = sqrt( sum(d3.^2) / max(8*(Nr-1),1) );  % 三差法全局 σ_ρ

% 时间戳（全部用右端点）
t_d1 = t_rx_use(2:end);
t_d2 = t_rx_use(3:end);
t_d3 = t_rx_use(4:end);

% ========== 8) 滑动 / 分块误差序列 ==========
[sig_seq, sig_t] = local_sigma_sequence(d3, t_d3, winN, stride);

% ========== 9) 回写到 trk ==========
if UseWinOnly
    % 仅窗口结果写入主字段（注意：这里的一点间隔就是 BaseStep_ms 毫秒）
    trk.t_rx_s       = t_rx_use;
    trk.t_tx_s       = t_tx_use;
    trk.rho_obs_m    = rho_use;
    trk.pr_d1_m      = d1;    trk.pr_d1_t_s = t_d1;
    trk.pr_d2_m      = d2;    trk.pr_d2_t_s = t_d2;
    trk.pr_d3_m      = d3;    trk.pr_d3_t_s = t_d3;
    trk.pr_sigma_m   = sigma_global;
    trk.pr_sigma_seq_m = sig_seq;
    trk.pr_sigma_t_s   = sig_t;
    trk.pr_sigma_winN  = winN;
    trk.pr_sigma_stride= stride;
    trk.pr_meta = struct('Fc_code',Fc_code,'tow0_s',tow0_s, ...
                         'Fs',Fs,'BaseStep_ms',BaseStep_ms, ...
                         'note','窗口+分段(UseWindowOnly=true)。', ...
                         'WinSec',WinSec,'TDiffPerErr',winN,'ErrStride',stride);
else
    % 全段结果写入主字段；窗口结果单独放到 pr_window
    trk.t_rx_s       = t_rx_blk;
    trk.t_tx_s       = t_tx_blk;
    trk.rho_obs_m    = rho_blk;

    trk.pr_d1_m      = d1;    trk.pr_d1_t_s = t_d1;
    trk.pr_d2_m      = d2;    trk.pr_d2_t_s = t_d2;
    trk.pr_d3_m      = d3;    trk.pr_d3_t_s = t_d3;
    trk.pr_sigma_m   = sigma_global;
    trk.pr_sigma_seq_m = sig_seq;
    trk.pr_sigma_t_s   = sig_t;
    trk.pr_sigma_winN  = winN;
    trk.pr_sigma_stride= stride;

    trk.pr_meta = struct('Fc_code',Fc_code,'tow0_s',tow0_s, ...
                         'Fs',Fs,'BaseStep_ms',BaseStep_ms, ...
                         'note','主字段为分段后的全时长；pr_window 为窗口结果。', ...
                         'TDiffPerErr',winN,'ErrStride',stride);

    if hasWin
        trk.pr_window = struct( ...
            'WinSec', WinSec, ...
            't_rx_s', t_rx_use, 't_tx_s', t_tx_use, 'rho_obs_m', rho_use, ...
            'd1_m', d1, 't_d1_s', t_d1, ...
            'd2_m', d2, 't_d2_s', t_d2, ...
            'd3_m', d3, 't_d3_s', t_d3, ...
            'sigma_m', sigma_global, ...
            'sigma_seq_m', sig_seq, 'sigma_t_s', sig_t, ...
            'TDiffPerErr', winN,'ErrStride', stride );
    end
end

% ========== 10) 可选保存到 .mat ==========
if ~isempty(saveMat)
    PR = struct();
    PR.t_rx_s = trk.t_rx_s; PR.t_tx_s = trk.t_tx_s; PR.rho_obs_m = trk.rho_obs_m;
    PR.d1_m   = trk.pr_d1_m; PR.t_d1_s = trk.pr_d1_t_s;
    PR.d2_m   = trk.pr_d2_m; PR.t_d2_s = trk.pr_d2_t_s;
    PR.d3_m   = trk.pr_d3_m; PR.t_d3_s = trk.pr_d3_t_s;
    PR.sigma_m = trk.pr_sigma_m;
    PR.sigma_seq_m = trk.pr_sigma_seq_m; PR.sigma_t_s = trk.pr_sigma_t_s;
    PR.meta   = trk.pr_meta;
    try
        save(saveMat,'PR','-v7.3');
    catch ME
        warning('保存 MAT 失败：%s', ME.message);
    end
end

% ========== 11) 绘图（可关掉：trk.plot_pr = false） ==========
if ~isfield(trk,'plot_pr'), trk.plot_pr = true; end
if trk.plot_pr
    figure('Color','w','Name','Pseudorange & Triple-difference noise');
    subplot(2,1,1);
    plot(trk.t_rx_s, trk.rho_obs_m/1e3,'LineWidth',1.1); grid on;
    xlabel('t_{rx} (s)'); ylabel('\rho^{obs} (km)');
    title(sprintf('Pseudorange (BaseStep = %.1f ms)', BaseStep_ms));

    subplot(2,1,2);
    plot(trk.pr_d3_t_s, trk.pr_d3_m,'LineWidth',1.1);
    grid on; hold on; yline(0,'k:'); hold off;
    xlabel('t_{rx} (s)'); ylabel('\Delta^3\rho (m)');
    title(sprintf('Triple diff, \\sigma_\\rho = %.3f m', trk.pr_sigma_m));

    if ~isempty(trk.pr_sigma_seq_m)
        figure('Color','w','Name','Pseudorange error');
        plot(trk.pr_sigma_t_s, trk.pr_sigma_seq_m,'LineWidth',1.2); grid on;
        xlabel('t_{rx} (s)'); ylabel('\sigma_\rho (m)');
        title(sprintf('Pseudorange error (win=%d, stride=%d)', winN, stride));
    end
end
end

% ===== 内部函数：计算滑动/分块伪距误差序列 =====
function [sig_seq, sig_t] = local_sigma_sequence(d3, t_d3, winN, stride)
    n = numel(d3);
    if n < winN
        sig_seq = []; sig_t = [];
        return;
    end
    idx_end = winN:stride:n;             % 每个窗口的右端索引
    sig_seq = zeros(numel(idx_end),1);
    sig_t   = zeros(numel(idx_end),1);
    k = 0;
    for ie = idx_end
        k = k + 1;
        win = d3(ie-winN+1:ie);
        sig_seq(k) = sqrt( sum(win.^2) / max(8*(winN-1),1) );
        sig_t(k)   = t_d3(ie);
    end
end

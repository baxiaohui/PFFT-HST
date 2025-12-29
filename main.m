% 主程序分为 labset采集信号 捕获 跟踪 伪距误差 bit同步 得到导航电文 得到的电文进行对比验证 剥离电文 载波误差对比
% Taibin Liu 2025.9.3
%
% 本程序目前主要适用于GPS L1C/A
clc; clear; close all;
fid = fopen('S_W7_signal_1.LS3W','rb');  % 使用模拟器接的LS3W数据
assert(fid>0, '无法打开文件'); 

CHAN         = 'A';           % 选择通道 A/B/C  labset数据一般按三通道进行采集数据
Fs           = 58e6;          % 采样率
fIF          = -6.58e6;       % 低中频（若已基带则设 0）
prn_list     = 2;             % 需要搜索的 PRN  也可进行1:32多星搜索
fd_min       = -8000;         % 多普勒搜索范围 (Hz)
fd_max       =  8000;
fd_step      =   100;         % 多普勒步进 (Hz)
noncoh_ms    =    10;         % 捕获的非相干累加次数 10×1ms  

% —— 捕获 ——
acq = l1ca_fft_acquire_ls3w(fid, CHAN, Fs, fIF, prn_list, ...
                            fd_min, fd_max, fd_step, noncoh_ms);

% 找到检测到的 PRN
det_idx = find([acq.detected]);
if isempty(det_idx)
    fclose(fid);
     error('未检测到有效卫星（可放宽阈值、扩大多普勒范围或增加 noncoh_ms）。');
end

% 选择要跟踪的 PRN：也可以遍历1:32全部跟踪
[~, best_local] = max([acq.metric_p2m]);
prn_sel   = prn_list(best_local);
fd_init   = acq(best_local).doppler;         % Hz
cp_init   = acq(best_local).codePhase_chp;   % chips

fprintf('>> 交接到跟踪：PRN=%d, 多普勒=%.0f Hz, 码相位=%.2f chips\n', prn_sel, fd_init, 1023-cp_init);

% —— 剥离导航电文所需配置 ——
opts = struct();                      % 先建一个空的，再逐项填写配置项
opts.ms          = 5000;            % 跟踪时长 单位ms  109000
opts.dll_bw      = 0.5;               % 码环带宽
opts.pll_bw      = 5;               % 载波环带宽
opts.EL          = 0.5;               % epl早迟间隔
opts.plot        = true;              % 画图
opts.start_fft_flag = 0;              % 是否从一开始就用FFT追踪
opts.acce_mps2 = -0.125;              % 开启采样点级多普勒补偿
opts.fft_spec_enable     = false;       % 三维图画图开关
opts.fft_spec_update_idx = 7;          % 第 2 次“成功更新”时绘图
opts.fft_spec_save_mat   = '3D_Spectrum_Plot.mat';   
c_light        = 3e8;
Fc_code        = 1.023e6;
fdot_code_Hz_s = opts.acce_mps2 / c_light * Fc_code;
kCode          = 0.5 * fdot_code_Hz_s / (Fs*Fs);

% —— 导航电文剥离 —— 
opts.nav_wipe_file.enable    = false;                             % 是否启动  true   false
opts.nav_wipe_file.bits_file = 'static_all_1.txt';                % 一定要有一个文件，不然程序无法运行 后续可改为需要剥离电文的文件
opts.nav_wipe_file.start_ms  = 10;                                % 此处为off 每个不同的数据起点不一致
opts.nav_wipe_file.group_ms  = 20;                                % 20ms/bit；若用“1ms电文数据”则可设为1

% —— 调用跟踪 —— 
trk = l1ca_track_ls3w(fid, CHAN, Fs, fIF, prn_sel, fd_init, 1023 - cp_init, opts);  %两种跟踪侧峰计算方法

% —— 伪距误差 —— 
trk = trk_add_pseudorange_dcode(trk, ...
    'Fs', Fs, ...
    'Fc_code', Fc_code, ...
    'tow0_s', 0, ...
    'rx_time0_s', 0, ...
    'kCode', kCode, ...           % 用你跟踪里那个 kCode
    'BaseStep_ms', 1000, ...      % 1 s 一点
    'WinSec', [30 98], ...        % 只看 30–90 s 区间
    'TDiffPerErr', 4, ...        % 每 10 个三差估一份 σ_ρ，可自己调
    'ErrStride', 1, ...
    'UseWindowOnly', true);



% —— 重画伪距误差 —— 
% plot_pr_from_mat('pseudorange_error_11dbhz_linear.mat');


% === 先bit同步，再导出导航电文 ===
[bits, info, out_bits, out_ms] = l1ca_dump_nav_bits_synced(trk, prn_sel, ...
    'Group', 20, 'PolarityFix', true, 'ColsPerLineBits', 50, ...
    'SaveMsAligned', true);

% 结束
fclose(fid);

%再次查看和保存跟踪结果，其中prn要对应数字
plot_l1ca_trk(trk, prn_list);


% plot_fft_spectrogram_from_mat('3D_Spectrum_Plot.mat', ...
%     'FreqPlanes', [-40 40], ...
%     'PlaneAlpha', 0.15);


% 对比得到的两个bit文件的起始点
% 数据较短的话至少 98% 以上匹配才算有效： 较长99%->100%
% 理论上强信号因该是100%一致  但此处为什么不是按100%
% 因为跟踪过程是逐渐稳定的，因此最开始的一些bit可能会出错，后续稳定后导航电文即是完全一致的
%%%'nav_bits_PRN02_20250908_005023_80s_nice.txt','nav_bits_PRN02_20250905_164205.txt'
%%% 'nav_bits_PRN02_20251009_053359_4mins.txt','nav_bits_PRN02_20251008_194234_10dblongtime.txt'
% [start_idx, stats] = align_bitstream_files('static_all_1.txt','nav_bits_PRN02_20251202_232322_7dbhz_longtime.txt', ...
%     'MinFrac', 0.1, ...     % 至少 98% 一致才算有效    'MinOverlap', 100, ...   % 至少重叠 100 比特
%     'TryInversion', true);   % 允许整体极性翻转以取更优

% %%%极性翻转  当上面对齐函数输出 翻转=1 时，运行下面程序使得目标文件的 0 - 1 反转
%  invert01_file('static_all.txt', 'static_all_1.txt');


% %绘画保存下来数据对应的跟踪结果
% S = load('plotdata_PRN02_9dbhz_longtime.mat','plotdata'); pd = S.plotdata;
% figure('Name', sprintf('PRN %d - from saved', pd.prn), 'Color','w');
% subplot(3,1,1); plot(pd.t_s,pd.E_mag); hold on; plot(pd.t_s,pd.PromptMag); plot(pd.t_s,pd.L_mag); grid on; title('E/P/L');
% subplot(3,1,2); plot(pd.t_s,pd.dopp_Hz,'LineWidth',1.1); grid on; title('Doppler');
% subplot(3,1,3); if ~isempty(pd.CN0_dBHz), plot(pd.CN0_t_s,pd.CN0_dBHz,'-o','LineWidth',1.1); ylim([20 55]); else, plot(pd.t_s,nan(size(pd.t_s))); end
% grid on; title('CN0');
% 
% mean(pd.CN0_dBHz(pd.CN0_t_s>=3 & pd.CN0_t_s<=10), 'omitnan')
   

%   rmse = compare_saved_doppler('plotdata_PRN02_54dbhz_longtime_4min.mat','plotdata_PRN02_10dbhz_linear_final_0.1.mat','49dbhz','6dbhz', true, [0 109]);


% 可打印一些收敛信息
% if ~isempty(trk.t_ms)
%     fprintf('跟踪完成：最后 0.5 s 内多普勒均值=%.1f Hz，码速偏差=%.1f Hz\n', ...
%         mean(trk.dopp_Hz(max(1,end-500):end)), ...
%         mean(trk.code_rate(max(1,end-500):end))-1.023e6);
% end

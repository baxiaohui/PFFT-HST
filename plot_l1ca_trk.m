function plot_l1ca_trk(trk, prn)
% Taibin Liu 2025.9.3
%
% 根据 trk 结构体重画 "E/P/L、Doppler、CN0、CodeFreq" 四图
% 同时把作图所需的最小数据保存到 plotdata_PRN%02d_*.mat

% 推断有效毫秒数（依据 P_I/P_Q 是否为 0）
loopcnt = find(~(trk.P_I==0 & trk.P_Q==0), 1, 'last');
if isempty(loopcnt)
    error('trk 里没有有效数据可画。');
end

t_s = (1:loopcnt)'/1000;

figure('Name', sprintf('PRN %d Tracking - EPL & Carrier & CN0 & CodeFreq', prn), 'Color','w');

% 1) E/P/L 幅度
subplot(4,1,1);
plot(t_s, trk.E_mag(1:loopcnt), 'DisplayName','Early'); hold on;
plot(t_s, hypot(trk.P_I(1:loopcnt), trk.P_Q(1:loopcnt)), 'DisplayName','Prompt');
plot(t_s, trk.L_mag(1:loopcnt), 'DisplayName','Late'); hold off;
grid on; ylabel('|Corr|'); title(sprintf('PRN %d - E/P/L magnitudes', prn)); legend('Location','best');

% 2) 多普勒估计
subplot(4,1,2);
plot(t_s, trk.dopp_Hz(1:loopcnt), 'LineWidth',1.1);
grid on; ylabel('Doppler (Hz)'); title('Carrier estimate');

% 3) CN0（20 ms）
subplot(4,1,3);
if isfield(trk,'CN0_dBHz') && ~isempty(trk.CN0_dBHz)
    plot(trk.CN0_t_s, trk.CN0_dBHz, '-o', 'LineWidth',1.1);
    ylim([20 55]);
else
    plot(t_s, NaN(size(t_s)));
end
grid on; ylabel('CN0 (dB-Hz)'); title('Estimated CN0 (20 ms)');

% 4) Code NCO 频偏 Δf (Hz)
subplot(4,1,4);
if isfield(trk,'code_off_Hz') && any(trk.code_off_Hz(1:loopcnt))
    plot(t_s, trk.code_off_Hz(1:loopcnt), 'LineWidth',1.1);
else
    plot(t_s, NaN(size(t_s)));
end
grid on; xlabel('Time (s)'); ylabel('\Delta f_{code} (Hz)');
title('Code NCO frequency offset from nominal (1.023 MHz)');

% ========= 保存再次作图所需的最小数据 =========
plotdata = struct();
plotdata.prn        = prn;
plotdata.loopcnt    = loopcnt;                                   % 有效毫秒数
plotdata.t_s        = t_s;                                       % 时间轴 (s, 1 ms 步进)
plotdata.E_mag      = trk.E_mag(1:loopcnt);                      % Early 幅度
plotdata.PromptMag  = hypot(trk.P_I(1:loopcnt), trk.P_Q(1:loopcnt)); % Prompt 幅度
plotdata.L_mag      = trk.L_mag(1:loopcnt);                      % Late 幅度
plotdata.dopp_Hz    = trk.dopp_Hz(1:loopcnt);                    % 载波多普勒

% CN0 原始采样（20 ms 间隔），若不存在则存空
if isfield(trk,'CN0_t_s') && ~isempty(trk.CN0_t_s)
    plotdata.CN0_t_s  = trk.CN0_t_s(:);
else
    plotdata.CN0_t_s  = [];
end
if isfield(trk,'CN0_dBHz') && ~isempty(trk.CN0_dBHz)
    plotdata.CN0_dBHz = trk.CN0_dBHz(:);
else
    plotdata.CN0_dBHz = [];
end

% 新增：码频与偏差
if isfield(trk,'code_rate') && ~isempty(trk.code_rate)
    plotdata.code_freq_Hz = trk.code_rate(1:loopcnt); % Hz
else
    plotdata.code_freq_Hz = [];
end
if isfield(trk,'code_off_Hz') && ~isempty(trk.code_off_Hz)
    plotdata.code_off_Hz  = trk.code_off_Hz(1:loopcnt); % Hz
else
    plotdata.code_off_Hz  = [];
end
if isfield(trk,'FCODOFF') && ~isempty(trk.FCODOFF)
    plotdata.FCODOFF      = trk.FCODOFF;               % [t_s, Δf_code]
else
    plotdata.FCODOFF      = [];
end

% 注意：保存文件名请自行修改以避免覆盖
savefile = sprintf('plotdata_PRN%02d_8dbhz_longtime.mat', prn);
save(savefile, 'plotdata');
fprintf('已保存作图数据到: %s\n', savefile);
end

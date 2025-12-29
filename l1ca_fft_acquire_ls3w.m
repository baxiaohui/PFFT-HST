function acq = l1ca_fft_acquire_ls3w(fid, chan, Fs, fIF, prn_list, doppler_min, doppler_max, doppler_step, noncoh_ms)
% Taibin Liu 2025.9.3
%
% FFT 并行码相位捕获（GPS L1 C/A），数据由 ls3w_read10() 从 LS3W 文件读取
% - 预缓冲 noncoh_ms × 1ms 数据，所有 PRN 共用同一时间窗
% - 捕获成功后自动绘制二维功率图与两条峰值曲线

% ------------ 基本参数 ------------
Ns_1ms  = round(Fs/1000);          % 每 1 ms 的样点数
n       = (0:Ns_1ms-1).';
fd_bins = doppler_min:doppler_step:doppler_max;
Nbins   = numel(fd_bins);
plot_flag = true;                  % 画图开关

% ------------ 预缓冲：所有 PRN 共用同一时间窗 ------------
[Xms, ms_done] = prebuffer_ms(fid, chan, Ns_1ms, noncoh_ms);
if ms_done == 0
    warning('没有足够数据用于捕获。'); 
end

% ------------ 输出初始化 ------------
acq = repmat(struct('detected',false,'metric_p2m',NaN,'metric_p2sp',NaN, ...
                    'peak',NaN,'codePhase_smp',NaN,'codePhase_chp',NaN, ...
                    'doppler',NaN,'dopplerBin',NaN), numel(prn_list),1);

% ------------ 主循环：逐 PRN 捕获 ------------
for ip = 1:numel(prn_list)
    prn = prn_list(ip);

    % --- 生成 1ms C/A 码并整形到 Fs ---
    ca1023 = ca_code_gen(prn);                 % ±1, 长度1023
    ca_1ms = ca_reshape_1ms(ca1023, Fs);       % 长度 Ns_1ms 的 ±1 序列
    CA_FFT = conj(fft(ca_1ms));                % 相关器频域模板（取共轭）

    % --- 非相干累加的功率图 ---
    pow_map = zeros(Ns_1ms, Nbins, 'single');

    % --- 对该 PRN：用缓冲的 ms_done 个毫秒做非相干累加 ---
    for mm = 1:ms_done
        x1ms = Xms(:,mm);
        for k = 1:Nbins
            w = exp(-1j*2*pi*(fIF + fd_bins(k))/Fs * n);   % 混频到 0Hz
            % 频域相关：IFFT{ FFT(x.*w) * conj(FFT(ca)) }
            R = ifft( fft(x1ms .* w) .* CA_FFT );
            pow_map(:,k) = pow_map(:,k) + single(abs(R).^2);
        end
    end

    % --- 峰值搜索（二维） ---
    [peak, linIdx] = max(pow_map(:));
    [cp_smp, kbin] = ind2sub(size(pow_map), linIdx);     % 码相位样点、bin索引
    dop_sel = fd_bins(kbin);

    mu_all = mean(pow_map(:));
    metric_p2m = double(peak / mu_all);

    W = round(0.5 * Fs/1.023e6);                         % 约±0.5芯片宽
    v = pow_map(:,kbin);
    L = numel(v);
    guard = false(L,1);
    i1 = max(1, cp_smp - W);
    i2 = min(L, cp_smp + W);
    guard(i1:i2) = true;
    v_guarded = v; 
    v_guarded(guard) = -inf;
    second_peak = max(v_guarded);
    metric_p2sp = double(peak / max(second_peak, eps));

    % --- 保存结果 ---
    acq(ip).detected       = metric_p2m > 2.5 && metric_p2sp > 1.5; 
    acq(ip).metric_p2m     = metric_p2m;
    acq(ip).metric_p2sp    = metric_p2sp;
    acq(ip).peak           = double(peak);
    acq(ip).codePhase_smp  = cp_smp-1;               
    acq(ip).codePhase_chp  = (cp_smp-1) * (1.023e6/Fs); 
    acq(ip).doppler        = dop_sel;
    acq(ip).dopplerBin     = kbin;

    % --- 打印 ---
    fprintf('PRN %2d | det=%d | p2m=%.2f | p2sp=%.2f | fd=%6.0f Hz | cp=%5d smp (%.2f chips)\n',...
            prn, acq(ip).detected, acq(ip).metric_p2m, acq(ip).metric_p2sp, ...
            acq(ip).doppler, acq(ip).codePhase_smp, acq(ip).codePhase_chp);

    % --- 可视化：仅对捕获成功的 PRN 画图 ---
    if plot_flag && acq(ip).detected
        y_chips = (0:Ns_1ms-1).' * (1.023e6/Fs); 
        PowdB   = 10*log10(pow_map + eps);
        figure('Name', sprintf('Acq Map - PRN %d', prn), 'Color', 'w');
        imagesc(fd_bins, y_chips, PowdB); axis xy;
        xlabel('Doppler (Hz)'); ylabel('Code phase (chips)');
        title(sprintf('PRN %d | noncoh=%d ms | fd=%d Hz | code=%.2f chips', ...
                      prn, ms_done, dop_sel, y_chips(cp_smp)));
        colormap(parula); colorbar;
        caxis([max(PowdB(:))-25, max(PowdB(:))]);

        % 标出峰值
        hold on;
        plot(dop_sel, y_chips(cp_smp), 'wo', 'MarkerSize', 8, 'LineWidth', 1.5);
        plot([fd_bins(1) fd_bins(end)], [y_chips(cp_smp) y_chips(cp_smp)], 'w--');
        plot([dop_sel dop_sel], [y_chips(1) y_chips(end)], 'w--');
        hold off;

        max_vs_fd   = squeeze(max(pow_map,[],1));
        figure('Name', sprintf('Max over code vs fd - PRN %d', prn), 'Color','w');
        plot(fd_bins, 10*log10(max_vs_fd+eps), 'LineWidth',1.2);
        grid on; xlabel('Doppler (Hz)'); ylabel('Power (dB)');
        title(sprintf('PRN %d | Peak over code vs Doppler', prn));

        max_vs_code = squeeze(max(pow_map,[],2));
        figure('Name', sprintf('Max over fd vs code - PRN %d', prn), 'Color','w');
        plot(y_chips, 10*log10(max_vs_code+eps), 'LineWidth',1.2);
        grid on; xlabel('Code phase (chips)'); ylabel('Power (dB)');
        title(sprintf('PRN %d | Peak over Doppler vs Code', prn));
    end
end
end

% ========= 预缓冲 noncoh_ms × 1ms =========
function [Xms, ms_done] = prebuffer_ms(fid, chan, Ns_1ms, noncoh_ms)
fifo_state = complex([],[]);
eof = false;
Xms = complex(zeros(Ns_1ms, noncoh_ms, 'single'));
ms_done = 0;
for mm = 1:noncoh_ms
    [x1ms, fifo_state, eof] = readN_1ms(fid, chan, Ns_1ms, fifo_state);
    if eof || numel(x1ms) < Ns_1ms, break; end
    ms_done = mm;
    Xms(:,mm) = x1ms;
end
end

% ========= 读取恰好 1 ms =========
function [x1ms, fifo_state, eof] = readN_1ms(fid, chan, N, fifo_state)
eof = false;
while numel(fifo_state) < N
    [iq_vec, eof] = ls3w_read10(fid, chan);
    if eof || isempty(iq_vec), break; end
    fifo_state = [fifo_state; iq_vec];
end
if numel(fifo_state) >= N
    x1ms = fifo_state(1:N);
    fifo_state(1:N) = [];
else
    x1ms = fifo_state(:);
    fifo_state = complex([],[]);
end
end

% ========= C/A 码生成（1023芯片，±1） =========
function ca = ca_code_gen(prn)
g2taps = [ ...
    2 6; 3 7; 4 8; 5 9; 1 9; 2 10; 1 8; 2 9; 3 10; 2 3; ...
    3 4; 5 6; 6 7; 7 8; 8 9; 9 10; 1 4; 2 5; 3 6; 4 7; ...
    5 8; 6 9; 1 3; 4 6; 5 7; 6 8; 7 9; 8 10; 1 6; 2 7; ...
    3 8; 4 9; 5 10; 4 10; 1 7; 2 8; 4 10; 1 8; 2 9; 3 10; ...
    2 3; 3 4; 4 5; 5 6; 6 7; 7 8; 8 9; 9 10; 1 9; 2 10; ...
    1 3; 2 4; 3 5; 4 6; 5 7; 6 8; 7 9; 8 10; 1 4; 2 5; ...
    3 6; 4 7; 5 8; 6 9; 1 6; 2 7; 3 8; 4 9; 5 10; 1 7; ...
    2 8; 3 9; 4 10; 1 8; 2 9; 3 10; 2 3; 3 4; 4 5; 5 6; ...
    6 7; 7 8; 8 9; 9 10; 1 9; 2 10; 1 2; 2 3; 3 4; 4 5; ...
    5 6; 6 7; 7 8; 8 9; 9 10; 1 10; 1 4; 2 5; 3 6; 4 7; ...
    5 8; 6 9; 7 10; 1 7; 2 8; 3 9; 4 10];
if prn < 1 || prn > size(g2taps,1)
    error('PRN 超出内置表范围 (1..%d)。', size(g2taps,1));
end
G1 = -ones(1,10);  % 用 ±1 表示
G2 = -ones(1,10);
ca  = zeros(1,1023);
for k = 1:1023
    ca(k)  = G1(end);
    g1_fb  = G1(3)*G1(10);                  % x10 ⊕ x3
    t      = g2taps(prn,:);
    g2_out = G2(t(1)) * G2(t(2));           % 两抽头异或
    ca(k)  = ca(k) * g2_out;                % G1 ⊕ G2_out

    G1 = [g1_fb, G1(1:9)];                  % 右移
    g2_fb = G2(2)*G2(3)*G2(6)*G2(8)*G2(9)*G2(10); % x10⊕x9⊕x8⊕x6⊕x3⊕x2
    G2 = [g2_fb, G2(1:9)];
end
end

% ========= 将 1023 芯片整形为 1ms、长度 Ns_1ms =========
function ca_1ms = ca_reshape_1ms(ca1023, Fs)
Ns_1ms = round(Fs/1000);
chipRate = 1.023e6;
idx = floor( mod( (0:Ns_1ms-1) * (chipRate/Fs), 1023) ) + 1; % 1..1023
ca_1ms = single(ca1023(idx).');           % 列向量，±1
end

% ========= LS3W（2bit -> I/Q -> ±1） =========
function [iq_vec, eof] = ls3w_read10(fid, chan)
b = fread(fid, [8 1], 'uint8=>uint8');
if numel(b) < 8
    iq_vec = complex([],[]);
    eof = true;  return;
end
eof = false;
xA = zeros(10,1,'uint8'); xB = xA; xC = xA;
xA(1) = bitand(bitshift(b(8), -2), 3);  xB(1) = bitand(b(8), 3);            xC(1) = bitand(bitshift(b(7), -6), 3);
xA(2) = bitand(bitshift(b(7), -4), 3);  xB(2) = bitand(bitshift(b(7), -2),3);xC(2) = bitand(b(7), 3);
xA(3) = bitand(bitshift(b(6), -6), 3);  xB(3) = bitand(bitshift(b(6), -4),3);xC(3) = bitand(bitshift(b(6), -2),3);
xA(4) = bitand(b(6), 3);                xB(4) = bitand(bitshift(b(5), -6),3);xC(4) = bitand(bitshift(b(5), -4),3);
xA(5) = bitand(bitshift(b(5), -2), 3);  xB(5) = bitand(b(5), 3);            xC(5) = bitand(bitshift(b(4), -6), 3);
xA(6) = bitand(bitshift(b(4), -4), 3);  xB(6) = bitand(bitshift(b(4), -2),3);xC(6) = bitand(b(4), 3);
xA(7) = bitand(bitshift(b(3), -6), 3);  xB(7) = bitand(bitshift(b(3), -4),3);xC(7) = bitand(bitshift(b(3), -2),3);
xA(8) = bitand(b(3), 3);                xB(8) = bitand(bitshift(b(2), -6),3);xC(8) = bitand(bitshift(b(2), -4),3);
xA(9) = bitand(bitshift(b(2), -2), 3);  xB(9) = bitand(b(2), 3);            xC(9) = bitand(bitshift(b(1), -6), 3);
xA(10)= bitand(bitshift(b(1), -4), 3);  xB(10)= bitand(bitshift(b(1), -2),3);xC(10)= bitand(b(1), 3);
switch upper(chan)
    case 'A', x = xA;
    case 'B', x = xB;
    case 'C', x = xC;
    otherwise, error('CHAN 必须为 A/B/C');
end
Ibit  = bitshift(x, -1);
Qbit  = bitand(x, 1);
I     = 2*double(Ibit) - 1;
Q     = 2*double(Qbit) - 1;
iq_vec = complex(I, Q);
end

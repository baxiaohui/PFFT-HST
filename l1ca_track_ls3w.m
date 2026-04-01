function trk = l1ca_track_ls3w(fid, chan, Fs, fIF, prn, init_dopp_Hz, init_code_chips, opts)
% Taibin Liu 2025.9.3
%
% 跟踪每次送入 1ms 数据；支持码环/载波环 + 可选多 ms FFT 载波追踪（开关: start_fft_flag）
% 支持在跟踪过程中切换码环/载波环参数与载波追踪策略。

% ---------- 数据文件校验 ----------
assert(isscalar(fid) && fid>0, ...
    '输入 fid 无效：请先用 [fid,msg]=fopen(path,''rb''); 确保 fid>0。');

% ---------- 默认参数 ----------
if ~exist('opts','var') || isempty(opts), opts = struct; end
if ~isfield(opts,'ms')            || isempty(opts.ms),            opts.ms = 20000; end
if ~isfield(opts,'dll_bw')        || isempty(opts.dll_bw),        opts.dll_bw = 1.0; end
if ~isfield(opts,'pll_bw')        || isempty(opts.pll_bw),        opts.pll_bw = 5.0; end
if ~isfield(opts,'EL')            || isempty(opts.EL),            opts.EL = 0.5; end
if ~isfield(opts,'plot')          || isempty(opts.plot),          opts.plot = true; end
if ~isfield(opts,'start_fft_flag')|| isempty(opts.start_fft_flag),opts.start_fft_flag = 0; end

% --- FFT 三维谱图绘制/保存选项 ---
if ~isfield(opts,'fft_spec_enable')      || isempty(opts.fft_spec_enable),      opts.fft_spec_enable = false; end
if ~isfield(opts,'fft_spec_update_idx')  || isempty(opts.fft_spec_update_idx),  opts.fft_spec_update_idx = 2; end
if ~isfield(opts,'fft_spec_sec')         || isempty(opts.fft_spec_sec),         opts.fft_spec_sec = [];     end  % [t1 t2]
if ~isfield(opts,'fft_spec_save_mat'),   opts.fft_spec_save_mat = ''; end       % '' 表示不单独保存 .mat

% ---- 采样点级多普勒率补偿----
if ~isfield(opts,'acce_mps2') || isempty(opts.acce_mps2), opts.acce_mps2 = 0; end

% ---- 导航电文“从文件剥离”开关 ----
navF_enable   = false;
navF_start_ms = inf;
navF_bits     = [];
navF_G        = 20;   % GPS L1C/A = 20 ms/bit
if isfield(opts,'nav_wipe_file') && ~isempty(opts.nav_wipe_file)
    nwf = opts.nav_wipe_file;
    if isfield(nwf,'enable')    && ~isempty(nwf.enable),    navF_enable   = logical(nwf.enable); end
    if isfield(nwf,'start_ms')  && ~isempty(nwf.start_ms),  navF_start_ms = round(nwf.start_ms); end
    if isfield(nwf,'group_ms')  && ~isempty(nwf.group_ms),  navF_G        = round(nwf.group_ms); end
    if isfield(nwf,'bits_file') && ~isempty(nwf.bits_file)
        navF_bits = local_read_bits_file(char(nwf.bits_file));
    end
end
navF_enable = navF_enable && ~isempty(navF_bits);

% ---------- 常量 ----------
Fc_code  = 1.023e6;
Frf      = 1.57542e9;
coef_cr  = Frf/Fc_code;
Ns_1ms   = round(Fs/1000);
n        = (0:Ns_1ms-1).';
Tcoh     = 1e-3;
twopi    = 2*pi;
bitperiod= 20;
T        = 1e-3; % 1 ms
Freq_sample = Fs;
Freq_code   = Fc_code;

% ---------- 多普勒率由加速度得到 ----------
c_light = 3e8;
fdot_carrier_Hz_s = opts.acce_mps2 / c_light * Frf;
fdot_code_Hz_s    = opts.acce_mps2 / c_light * Fc_code;
use_fdot          = (fdot_carrier_Hz_s ~= 0) || (fdot_code_Hz_s ~= 0);

kCarr = 0.5 * fdot_carrier_Hz_s / (Fs*Fs);
kCode = 0.5 * fdot_code_Hz_s    / (Fs*Fs);

% ---------- 生成 PRN 码（±1） ----------
ca1023 = ca_code_gen(prn);

% ---------- NCO 初值 ----------
f_carrier_Hz    = fIF + init_dopp_Hz;
dphi_carrier    = f_carrier_Hz / Fs;                  % cycles/sample
phi_carrier_cyc = 0;
f_code_Hz       = Fc_code + init_dopp_Hz / coef_cr;   % chips/s
dcode           = f_code_Hz / Fs;                     % chips/sample
phi_code_chip   = mod(init_code_chips, 1023);

% ---------- 二阶 PLL/DLL 系数 ----------
% 载波环
cp1 = 8/3 * opts.pll_bw;
cp2 = (cp1^2)/2 * (Tcoh/2);
vn = 0; vn_1 = 0; pd = 0; pd_1 = 0;
% 码环
cd1 = 8/3 * opts.dll_bw;
cd2 = (cd1^2)/2 * (Tcoh/2);
vo = 0; vo_1 = 0; cd = 0; cd_1 = 0;

% ---------- 记录 ----------
Nms      = round(opts.ms);
do_plot  = logical(opts.plot);
start_fft_flag = opts.start_fft_flag;

trk.t_ms      = (1:Nms).';
trk.P_I       = zeros(Nms,1);
trk.P_Q       = zeros(Nms,1);
trk.E_mag     = zeros(Nms,1);
trk.L_mag     = zeros(Nms,1);
trk.dopp_Hz   = zeros(Nms,1);
trk.code_rate = zeros(Nms,1);     % 每 ms 的码NCO输出频率 (Hz)
trk.code_off_Hz = zeros(Nms,1);   % 每 ms 的码频偏差 Δf (Hz) = f_code_out - Fc_code
trk.CN0_dBHz  = [];
trk.CN0_t_s   = [];
FCODE         = zeros(Nms,2);     % [t_s, Δf_code_Hz]

% ---------- 相关器阵列 ----------
LocalCorreArray   = -1.5:0.1:1.5;
LengthCorreArray  = length(LocalCorreArray);
mid               = (LengthCorreArray+1)/2;
corrsum           = zeros(1,LengthCorreArray);
cor               = zeros(1,LengthCorreArray);
corrcohsum_carr   = zeros(1,LengthCorreArray);
corrcohsum_code   = zeros(1,LengthCorreArray);
corrnoncohsum_code= zeros(1,LengthCorreArray);

% ---------- FFT 相关变量 ----------
use_fft_track            = start_fft_flag;      % 0=环路, 1=FFT
fft_corrsum              = 0;
fft_cor_count            = 0;
cor_ms                   = 3;                   % 每 cor_ms ms 累加一次
fft_track_segcnt         = 0;
fft_track_segnum         = 1000;                % 一段 FFT 的元素数（每元素=一个 cor_ms 累加块）
fftarray                 = zeros(1,fft_track_segnum);
partial_fft              = 40;                  % 仍用于“近零频”细化与阈值判决
fdotmaxvalue             = 2;
fdot_array               = -fdotmaxvalue:0.1:fdotmaxvalue;
x1_matrix                = zeros(fft_track_segnum, numel(fdot_array));
continue_un_update_num   = 0;
continue_update_num      = 0;
fft_update_result        = [];
log_filename             = 'fft_track_log.txt';

% --- FFT 可视化相关状态 ---
fft_update_total   = 0;        % 累计“成功 FFT 更新”次数
fft_spec_plotted   = false;    % 已绘图标记

% ---------- CN0 估计 ----------
Mcn0 = 20;
Pbuf = complex(zeros(Mcn0,1));
pbix = 0;
accum = complex(zeros(bitperiod,1));

% ---------- 读数据用 FIFO ----------
persistent fifo_state_local
fifo_state_local = complex([],[]);
mscountL = 0;
loopcnt  = 0;
bitnumL  = 1;

% ---------- 码环非相干变量 ----------
codeloop_cohtime     = 2;   % 2ms 相干
codeloop_noncohtime  = 1;  % 非相干次数
codeloop_noncohcnt   = 0;

% ---------- 载波环支持多 ms 相干 ----------
carrierlooporder = 2;      % 2阶或3阶
carrierloop_cohtime = 2;   % 可随时修改为多 ms 相干
bn_carr = opts.pll_bw;     % 当前载波带宽
cp1_2nd = 8/3*bn_carr;
cp2_2nd = (cp1_2nd*cp1_2nd)/2 * (T*carrierloop_cohtime/2);
cp1_3rd = 60/23*bn_carr;
cp2_3rd = (cp1_3rd*cp1_3rd)*4/9 * (T*carrierloop_cohtime/2);
cp3_3rd = (cp1_3rd*cp1_3rd*cp1_3rd)*2/27 * (T*carrierloop_cohtime)^2/4;
vn_2 = 0; pd_2 = 0;
flag = 1;

% ---------- 采样点触发的参数切换（只触发一次的标志） ----------
applied_at_ns = false;
applied_at_ms = false;
thresh_ns_samples = round(Fs * 29);  % 示例阈值
thresh_ms_samples = round(Fs * 92);  % 示例阈值

while loopcnt < Nms
    [x1ms, fifo_state_local, eof] = readN_1ms(fid, chan, Ns_1ms, fifo_state_local);
    if eof || numel(x1ms) < Ns_1ms
        warning('数据不足，提前结束。');
        break;
    end

    % 导航电文剥离
    if navF_enable && (loopcnt >= navF_start_ms)
        bit_idx = floor((loopcnt - navF_start_ms)/navF_G) + 1; % 1-based
        if bit_idx >= 1 && bit_idx <= numel(navF_bits)
            sign_ms = 2*navF_bits(bit_idx) - 1;   % 0->-1, 1->+1
            x1ms = x1ms * sign_ms;
        end
    end

    % ===== 本 ms 相关 =====
    if use_fdot
        phi_vec_cyc  = phi_carrier_cyc + dphi_carrier * n + kCarr * (n.^2);   % cycles
        phi_code_vec = phi_code_chip   + dcode         * n + kCode * (n.^2);  % chips
    else
        phi_vec_cyc  = phi_carrier_cyc + dphi_carrier * n;
        phi_code_vec = phi_code_chip   + dcode         * n;
    end
    carr = exp(-1j * twopi * phi_vec_cyc);

    idxP = floor(mod(phi_code_vec,        1023)) + 1;
    idxE = floor(mod(phi_code_vec-opts.EL,1023)) + 1;
    idxL = floor(mod(phi_code_vec+opts.EL,1023)) + 1;
    cP = single(ca1023(idxP).');
    cE = single(ca1023(idxE).');
    cL = single(ca1023(idxL).');

    y = x1ms .* carr;
    P = sum(y .* cP);
    E = sum(y .* cE);
    L = sum(y .* cL);

    corrsum(:) = 0;
    corrsum(mid-5) = E;
    corrsum(mid+0) = P;
    corrsum(mid+5) = L;

    loopcnt = loopcnt + 1;
    cor = cor + corrsum;
    corrcohsum_carr = corrcohsum_carr + corrsum;
    corrcohsum_code = corrcohsum_code + corrsum;

    trk.P_I(loopcnt)   = real(P);
    trk.P_Q(loopcnt)   = imag(P);
    trk.E_mag(loopcnt) = abs(E);
    trk.L_mag(loopcnt) = abs(L);

    total_samples = loopcnt * Ns_1ms;

    % ----- 按采样点切换配置 -----
    if ~applied_at_ns && (total_samples >= thresh_ns_samples)
        % 码环参数
        codeloop_cohtime    = 20;
        codeloop_noncohtime = 50;
        codeloop_noncohcnt  = 0;
        bn_code = 0.2;
        cd1 = 8/3 * bn_code;
        cd2 = (cd1*cd1)/2 * (T*codeloop_cohtime*codeloop_noncohtime/2);

        % 载波环参数
        carrierloop_cohtime = 20;
        bn_carr = 2;
        cp1_2nd = 8/3*bn_carr;
        cp2_2nd = (cp1_2nd*cp1_2nd)/2 * (T*carrierloop_cohtime/2);
        cp1_3rd = 60/23*bn_carr;
        cp2_3rd = (cp1_3rd*cp1_3rd)*4/9 * (T*carrierloop_cohtime/2);
        cp3_3rd = (cp1_3rd*cp1_3rd*cp1_3rd)*2.0/27.0 * (T*carrierloop_cohtime)^2/4.0;

        % 切换载波追踪策略：启用 FFT
        use_fft_track = 1;

        % 清空当前累加
        corrcohsum_carr    = zeros(1, LengthCorreArray);
        corrcohsum_code    = zeros(1, LengthCorreArray);
        corrnoncohsum_code = zeros(1, LengthCorreArray);

        applied_at_ns = true;
    end

    if ~applied_at_ms && (total_samples >= thresh_ms_samples)
        % 码环参数
        codeloop_cohtime    = 2;
        codeloop_noncohtime = 10;
        codeloop_noncohcnt  = 0;
        bn_code = 1;
        cd1 = 8/3 * bn_code;
        cd2 = (cd1*cd1)/2 * (T*codeloop_cohtime*codeloop_noncohtime/2);

        % 载波环参数
        carrierloop_cohtime = 5;
        bn_carr = 10;
        cp1_2nd = 8/3*bn_carr;
        cp2_2nd = (cp1_2nd*cp1_2nd)/2 * (T*carrierloop_cohtime/2);
        cp1_3rd = 60/23*bn_carr;
        cp2_3rd = (cp1_3rd*cp1_3rd)*4/9 * (T*carrierloop_cohtime/2);
        cp3_3rd = (cp1_3rd*cp1_3rd*cp1_3rd)*2.0/27.0 * (T*carrierloop_cohtime)^2/4.0;

        % 清空当前累加
        corrcohsum_carr    = zeros(1, LengthCorreArray);
        corrcohsum_code    = zeros(1, LengthCorreArray);
        corrnoncohsum_code = zeros(1, LengthCorreArray);
        use_fft_track = 0;
        applied_at_ms = true;
    end

    % ===== CN0 估计 =====
    pbix = pbix + 1; Pbuf(pbix) = P;
    if pbix == Mcn0
        NBP = abs(sum(Pbuf))^2;
        WBP = sum(abs(Pbuf).^2);
        NP  = NBP / max(WBP, eps);
        if NP <= 1
            CN0 = NaN;
        else
            CN0 = 10*log10( (NP - 1) / max(Mcn0 - NP, eps) * (1/Tcoh) );
        end
        trk.CN0_dBHz(end+1,1) = CN0;
        trk.CN0_t_s(end+1,1)  = (loopcnt - Mcn0/2) * 1e-3;
        pbix = 0;
    end

    mscountL = mod(mscountL, bitperiod) + 1;
    accum(mscountL) = P;

    % =========================
    %    载波更新（use_fft_track 判断 + 多 ms 相干触发）
    % =========================
    mscountL1_bitperiod = mscountL;

    if (use_fft_track == 0)     % 使用载波环路
        if (mod(mscountL1_bitperiod, carrierloop_cohtime) == 0)
            P_carr = corrcohsum_carr(mid);
            pd = atan( imag(P_carr) / (real(P_carr) + eps) )/ (2*pi);
            delta_pd_n1 = pd - pd_1;
            delta_pd_n2 = pd_1 - pd_2;

            if (flag == 1)  % 相位延展处理
                if (abs(delta_pd_n1) >= 0.25)
                    if (delta_pd_n1 > 0), delta_pd_n1 = delta_pd_n1 - 0.5;
                    else,                  delta_pd_n1 = delta_pd_n1 + 0.5; end
                end
                if (abs(delta_pd_n2) >= 0.25)
                    if (delta_pd_n2 > 0), delta_pd_n2 = delta_pd_n2 - 0.5;
                    else,                  delta_pd_n2 = delta_pd_n2 + 0.5; end
                end
            end

            if (carrierlooporder == 2)
                vn = vn_1 + cp1_2nd * (delta_pd_n1) + cp2_2nd * (pd + pd_1);
            elseif (carrierlooporder == 3)
                vn = 2*vn_1 - vn_2 + cp1_3rd * (delta_pd_n1 - delta_pd_n2) + ...
                     cp2_3rd * (delta_pd_n1 + delta_pd_n2) + cp3_3rd * (pd + 2*pd_1 + pd_2);
            else
                vn = vn_1 + cp1_2nd * (delta_pd_n1) + cp2_2nd * (pd + pd_1);
            end

            pll_lp_out   = vn - vn_1;
            dphi_carrier = dphi_carrier + pll_lp_out / Fs;

            vn_2 = vn_1;  vn_1 = vn;
            pd_2 = pd_1;  pd_1 = pd;

            corrcohsum_carr = zeros(1, LengthCorreArray);
        end

        trk.dopp_Hz(loopcnt) = dphi_carrier*Fs - fIF;

    else
        %%%%%%%%%%%%% 多毫秒相干 电文在前面部分进行的剥离
        fft_cor_count = fft_cor_count + 1;
        fft_corrsum = fft_corrsum + corrsum(mid+0);

        if mod(fft_cor_count, cor_ms) == 0
            fft_track_segcnt = fft_track_segcnt + 1;
            fftarray(fft_track_segcnt) = fft_corrsum;
            fft_corrsum = 0;

            if fft_track_segcnt == fft_track_segnum
                fft_track_segcnt = 0;

                % ==== 为三维谱图准备“总谱矩阵”（行=fdot，列=整段 FFT bin；仅在启用时）====
                if opts.fft_spec_enable && ~fft_spec_plotted
                    Nfft = fft_track_segnum;
                    Amp_rows = zeros(length(fdot_array), Nfft);
                else
                    Amp_rows = []; 
                end

                % ---- 先在所有 kk 里找“主峰幅度最大”的候选----
                best_m1    = -Inf;
                best_n1    = 0;        % 主峰的有符号桶号（partial映射）
                best_m2    = 0;        % 记录较大一侧邻峰幅度（仅日志）
                best_n2    = 0;        % 记录该邻峰的有符号桶号（仅日志）
                best_kk    = NaN;      % 命中的 fdot 索引
                best_Xk    = 0;        % 主峰复谱
                best_Xl    = 0;        % 左邻复谱
                best_Xr    = 0;        % 右邻复谱
                best_ymean = 0;        % 门限使用的谱均值（取最佳 kk 的均值）

                for kk = 1:length(fdot_array)
                    % 1) 多普勒率去斜 + FFT
                    x1 = fft( fftarray .* exp(-1j*pi*fdot_array(kk)/(1000/cor_ms)/(1000/cor_ms)*(1:fft_track_segnum).^2) );
                    len_x1 = length(x1);

                    % 2) partial（近零频，保留细化/门限判决）
                    if len_x1 >= 2*partial_fft
                        partial_x1 = [x1(1:partial_fft), x1(end-partial_fft+1:end)];
                    else
                        partial_x1 = x1;
                    end
                    y1 = abs(partial_x1);
                    Lp = length(partial_x1);

                    % === 三维谱图（总谱）：把每个 kk 的整段 FFT 幅度存入矩阵 ===
                    if opts.fft_spec_enable && ~fft_spec_plotted
                        y_full = abs(fftshift(x1));
                        Amp_rows(kk, :) = y_full;
                    end

                    % 3) partial 内找主峰
                    [m1, idx] = max(y1);
                    if idx <= partial_fft
                        n0 = idx - 1;                          % 前半：0,1,2,...
                    else
                        n0 = - (2*partial_fft - idx) - 1;       % 后半：...,-2,-1
                    end

                    % 4) Quinn 需要相邻两侧
                    idx_l = mod(idx - 2, Lp) + 1;              % k-1
                    idx_r = mod(idx,     Lp) + 1;              % k+1
                    Xk = partial_x1(idx);
                    Xl = partial_x1(idx_l);
                    Xr = partial_x1(idx_r);

                    % 较大一侧邻峰的幅度/索引
                    if abs(Xr) >= abs(Xl)
                        m2 = abs(Xr);
                        if idx_r <= partial_fft, n2 = idx_r - 1; else, n2 = - (2*partial_fft - idx_r) - 1; end
                    else
                        m2 = abs(Xl);
                        if idx_l <= partial_fft, n2 = idx_l - 1; else, n2 = - (2*partial_fft - idx_l) - 1; end
                    end

                    % 5) 以主峰幅度最大为准，记录“最佳 kk”
                    if m1 > best_m1
                        best_m1    = m1;
                        best_n1    = n0;
                        best_m2    = m2;
                        best_n2    = n2;
                        best_kk    = kk;
                        best_Xk    = Xk;
                        best_Xl    = Xl;
                        best_Xr    = Xr;
                        best_ymean = mean(y1);   % 门限用最佳 kk 的均值
                    end
                end

                % ---- 多判决更新----
                thresh  = best_ymean * 2.5;    % 门限
                freqtmp = 0;
                if abs(best_n1) <= partial_fft/2
                    if best_m1 > thresh
                        den = (abs(best_Xk)^2) + 1e-30;                  % 防除零
                        a_plus  = real(best_Xr * conj(best_Xk)) / den;   % 右侧相关(k+1)
                        a_minus = real(best_Xl * conj(best_Xk)) / den;   % 左侧相关(k-1)
                        eps_q = 1e-6;
                        a_plus  = max(min(a_plus,  1 - eps_q), -1 + eps_q);
                        a_minus = max(min(a_minus, 1 - eps_q), -1 + eps_q);
                        d_plus  = -a_plus  / (1 - a_plus);
                        d_minus =  a_minus / (1 - a_minus);
                        tau = @(x) 0.25 * log(3*x.^2 + 6*x + 1) ...
                                 - (sqrt(6)/24) * log((x + 1 - sqrt(2/3)) ./ (x + 1 + sqrt(2/3)));

                        delta = 0.5 * (d_plus + d_minus) ...
                              + tau(d_plus.^2) - tau(d_minus.^2);
                        
                        if ~isfinite(delta)
                            delta = 0;
                        end
                        delta = max(min(real(delta), 0.5), -0.5);
                        binw    = 1000 / cor_ms / fft_track_segnum;
                        freqtmp = (best_n1 + delta) * binw;

                        dphi_carrier = dphi_carrier + (freqtmp + fdot_array(best_kk) * cor_ms/1000 * fft_track_segnum) / Fs;
                        continue_un_update_num = 0;
                        continue_update_num    = continue_update_num + 1;

                        % ====== 成功更新计数 & 触发绘图 ======
                        fft_update_total = fft_update_total + 1;
                        t_mid_s = (loopcnt - cor_ms*fft_track_segnum/2)/1000;
                        draw_by_update = isempty(opts.fft_spec_sec) && (fft_update_total == opts.fft_spec_update_idx);
                        draw_by_timer  = ~isempty(opts.fft_spec_sec) && ...
                                         (t_mid_s >= opts.fft_spec_sec(1)) && (t_mid_s <= opts.fft_spec_sec(2));

                        if opts.fft_spec_enable && ~fft_spec_plotted && (draw_by_update || draw_by_timer)
                            % —— 构造整谱横轴（与 fftshift 对齐，0 Hz 在中心）——
                            Nfft        = fft_track_segnum;
                            binw_Hz     = 1000/cor_ms/Nfft;  
                            freq_axis_Hz= ((-Nfft/2):(Nfft/2-1)) * binw_Hz;
                            doppler_axis= fdot_array(:);

                            % Q2 细化得到的峰点
                            peak_freq_q2_Hz = (best_n1 + delta) * binw_Hz;
                            peak_fdot_q2    = fdot_array(best_kk);
                            peak_amp_q2     = best_m1;

                            % —— 三维谱图 ——
                            [F, D] = meshgrid(freq_axis_Hz, doppler_axis);
                            figure('Color','w','Position',[80 80 880 560], 'Name','FFT spectrogram (full; after Doppler compensation)');
                            surf(F, D, Amp_rows, 'EdgeColor','none'); shading interp; hold on;
                            colormap parula; colorbar; view(30,30);
                            xlabel('Frequency (Hz)'); ylabel('Doppler rate (Hz/s)'); zlabel('Signal amplitude');
                            title(sprintf('Full FFT spectrogram (center t \\approx %.2fs)', t_mid_s));
                            contour3(F, D, Amp_rows, 12, 'k', 'LineWidth', 0.6);

                            plot3(peak_freq_q2_Hz, peak_fdot_q2, peak_amp_q2, 'ro', 'MarkerSize',8, 'MarkerFaceColor','r');
                            txt = sprintf('  f = %.4f Hz\\n  f\\_dot = %.4f Hz/s\\n  Amp = %.4f', ...
                                          peak_freq_q2_Hz, peak_fdot_q2, peak_amp_q2);
                            text(peak_freq_q2_Hz, peak_fdot_q2, peak_amp_q2, txt, 'Color','r', 'FontSize',10, ...
                                 'HorizontalAlignment','left', 'VerticalAlignment','bottom');
                            hold off;
                            try
                                frame = getframe(gcf); fig_rgb = frame.cdata;
                            catch
                                fig_rgb = []; 
                            end
                            trk.fft_spec = struct();
                            trk.fft_spec.A = Amp_rows;
                            trk.fft_spec.axes = struct('freq_Hz',freq_axis_Hz, ...
                                                       'fdot_Hzps',doppler_axis, ...
                                                       'binw_Hz',binw_Hz, ...
                                                       't_mid_s',t_mid_s);
                            trk.fft_spec.peak = struct('f_Hz',peak_freq_q2_Hz, ...
                                                       'fdot_Hzps',peak_fdot_q2, ...
                                                       'amp',peak_amp_q2, ...
                                                       'update_index',fft_update_total);
                            trk.fft_spec.fig_rgb = fig_rgb;

                            % —— 若指定了 .mat 路径，则单独保存 —— 
                            if ~isempty(opts.fft_spec_save_mat)
                                S = trk.fft_spec; 
                                try
                                    save(opts.fft_spec_save_mat, 'S', '-v7.3');
                                catch ME
                                    warning('保存谱图 .mat 失败：%s', ME.message);
                                end
                            end

                            fft_spec_plotted = true; % 只画一次
                        end
                        
                    else
                        continue_un_update_num = continue_un_update_num + 1;
                        continue_update_num    = 0;
                    end
                else
                    continue_un_update_num = continue_un_update_num + 1;
                    continue_update_num    = 0;
                end

                value = [best_m1, best_n1, best_m2, best_n2, best_kk];
                fft_update_result = [fft_update_result; ...
                    [continue_update_num, value, (freqtmp + fdot_array(value(5)) * cor_ms/1000 * fft_track_segnum), (dphi_carrier*Fs - fIF), continue_un_update_num, thresh] ];

                if continue_un_update_num >= 2
                    [esti_freq, flag1] = mysolve(fft_update_result); % 估计多普勒
                    if flag1 == 1
                        dphi_carrier = (fIF + esti_freq) / Fs;  % 载波频率步进
                    end
                end

                logfid = fopen(log_filename,'a');
                if logfid>0
                    fprintf(logfid,'loopcnt %d value %f %f %f %f %f thresh %f  %f  %f CN0 %f continue_un_update_num %d continue_update_num %d\n', ...
                        loopcnt, value(1), value(2), value(3), value(4), value(5), thresh, ...
                        dphi_carrier*Fs - fIF, delta , ...
                        (numel(trk.CN0_dBHz)>0)*trk.CN0_dBHz(end), ...
                        continue_un_update_num, continue_update_num);
                    fclose(logfid);
                end

                if continue_un_update_num >= 5
                    break;
                end
            end
        end
        trk.dopp_Hz(loopcnt) = dphi_carrier*Fs - fIF;
    end

    % =========================
    %    码环更新（相干+非相干）
    % =========================
    if (mod(loopcnt, codeloop_cohtime) == 0)
        codeloop_noncohcnt = codeloop_noncohcnt + 1;
        corrnoncohsum_code = corrnoncohsum_code + abs(corrcohsum_code).^2;
        corrcohsum_code = zeros(1, LengthCorreArray);

        if (codeloop_noncohcnt == codeloop_noncohtime)
            codeloop_noncohcnt = 0;
            Epow = corrnoncohsum_code(mid-5);
            Lpow = corrnoncohsum_code(mid+5);
            cd = (Epow - Lpow) / (Epow + Lpow + eps);
            vo = vo_1 + cd1*(cd - cd_1) + cd2*(cd + cd_1);
            dcode = dcode - (vo - vo_1)/Fs;                % 本地复现码频率（chips/sample）
            trk.code_rate(loopcnt) = dcode * Fs;           % Hz
            vo_1 = vo; cd_1 = cd;
            corrnoncohsum_code = zeros(1, LengthCorreArray);
        end
    end

    % ====== 每 ms 记录码频与偏差 ======
    code_dco_deltaL = dcode;                            % chips/sample
    f_code_out_Hz   = code_dco_deltaL * Freq_sample;    % Hz
    trk.code_rate(loopcnt)   = f_code_out_Hz;
    trk.code_off_Hz(loopcnt) = f_code_out_Hz - Freq_code;
    FCODE(loopcnt,:)         = [loopcnt/1000, trk.code_off_Hz(loopcnt)];
    trk.dcode(loopcnt,1)     = dcode;               % 计算伪距误差
    % ====== 推进到下一 ms ======
    if use_fdot
        phi_carrier_cyc = phi_carrier_cyc + dphi_carrier * Ns_1ms + kCarr * (Ns_1ms^2);
        phi_carrier_cyc = phi_carrier_cyc - floor(phi_carrier_cyc);

        phi_code_chip   = phi_code_chip   + dcode         * Ns_1ms + kCode * (Ns_1ms^2);
        phi_code_chip   = mod(phi_code_chip, 1023);

        dphi_carrier = dphi_carrier + 2*kCarr * Ns_1ms;
        dcode        = dcode        + 2*kCode * Ns_1ms;
    else
        phi_carrier_cyc = phi_carrier_cyc + dphi_carrier * Ns_1ms;
        phi_carrier_cyc = phi_carrier_cyc - floor(phi_carrier_cyc);
        phi_code_chip   = mod(phi_code_chip + dcode * Ns_1ms, 1023);
    end
end % while

% ---------- 保存 FCODE ----------
loopcnt = max(1, loopcnt);
trk.FCODOFF = FCODE(1:loopcnt, :);

% ---------- 常规定性作图 ----------
if do_plot && loopcnt >= 1
    t_s = (1:loopcnt)'/1000;
    figure('Name', sprintf('PRN %d Tracking - EPL & Carrier & CN0 & CodeFreq', prn), 'Color','w');

    subplot(4,1,1);
    plot(t_s, trk.E_mag(1:loopcnt), 'DisplayName','Early'); hold on;
    plot(t_s, hypot(trk.P_I(1:loopcnt), trk.P_Q(1:loopcnt)), 'DisplayName','Prompt');
    plot(t_s, trk.L_mag(1:loopcnt), 'DisplayName','Late'); hold off;
    grid on; ylabel('|Corr|'); title(sprintf('PRN %d - E/P/L magnitudes', prn)); legend('Location','best');

    subplot(4,1,2);
    plot(t_s, trk.dopp_Hz(1:loopcnt), 'LineWidth',1.1);
    grid on; ylabel('Doppler (Hz)'); title('Carrier estimate');

    subplot(4,1,3);
    if ~isempty(trk.CN0_dBHz)
        plot(trk.CN0_t_s, trk.CN0_dBHz, '-o', 'LineWidth',1.1);
        ylim([20 55]);
    else
        plot(t_s, NaN(size(t_s)));
    end
    grid on; ylabel('CN0 (dB-Hz)'); title('Estimated CN0 (20 ms)');

    subplot(4,1,4);
    plot(t_s, trk.code_off_Hz(1:loopcnt), 'LineWidth',1.1);
    grid on; xlabel('Time (s)'); ylabel('\Delta f_{code} (Hz)');
    title('Code NCO frequency offset from nominal (1.023 MHz)');
end
end

% ====== 读 1 ms ======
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

% ====== LS3W 解包（2bit -> I/Q -> ±1） ======
function [iq_vec, eof] = ls3w_read10(fid, chan)
b = fread(fid, [8 1], 'uint8=>uint8');
if numel(b) < 8
    iq_vec = complex([],[]); eof = true;  return;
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

% ====== C/A 码（±1） ======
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
G1 = -ones(1,10); G2 = -ones(1,10); ca = zeros(1,1023);
for k = 1:1023
    ca(k)  = G1(end);
    g1_fb  = G1(3)*G1(10);
    t      = g2taps(prn,:);
    g2_out = G2(t(1)) * G2(t(2));
    ca(k)  = ca(k) * g2_out;
    G1 = [g1_fb, G1(1:9)];
    g2_fb = G2(2)*G2(3)*G2(6)*G2(8)*G2(9)*G2(10);
    G2 = [g2_fb, G2(1:9)];
end
end

% ====== 本地读取 nav_bits_PRN*.txt  ======
function bits = local_read_bits_file(filepath)
fid = fopen(filepath,'r');
assert(fid>0, '无法打开导航比特文件: %s', filepath);
C = onCleanup(@() fclose(fid));
buf = fread(fid, Inf, '*char')';
buf = buf(buf=='0' | buf=='1');
assert(~isempty(buf), '导航比特文件为空或不含 0/1: %s', filepath);
bits = (buf == '1')';
bits = bits(:);
end

% ====== mysolve：外推算法 ======
function [esti_freq, flag1] = mysolve(fft_update_result)
[m,~] = size(fft_update_result);
arr = [];
ii = 0;
for i = m:-1:1   % 统计未更新前的值
    ii = ii + 1;
    if(fft_update_result(i,1) ~= 0)
        arr = [arr; [ii fft_update_result(i,8)] ];
    end
    if(ii>=10)
        break;
    end
end

ii = 0;
for i = m:-1:1   % 统计未更新的次数
    if(fft_update_result(i,1) ~= 0)
        break;
    else
        ii = ii + 1;
    end
end

[m2,~] = size(arr);
if(m2>=2)         % 采用之前更新的结果进行外推
    flag1 = 1;
    A = ones(m2,2);
    A(:,1) = arr(:,1);
    Y = arr(:,2);
    coef = (A'*A)\(A'*Y);
    esti_freq = coef(1)*(arr(1,1)-ii)+coef(2);
else
    flag1 = 0;
    esti_freq = 0;
end
end

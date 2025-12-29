function [bits, info, outfile_bits, outfile_ms] = l1ca_dump_nav_bits_synced(trk, prn, varargin)
% Taibin Liu 2025.9.3
%
% 先进行 bit 同步，再输出导航电文（0/1 比特流）的工具。
%%%其输出的导航电文起始位置 = 你传进来的 trk.P_I 的第 off+1 个毫秒（off∈[0,19]） 即开始跟踪后的第一个bit沿。
p = inputParser;
addParameter(p,'Group',20,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'PolarityFix',true,@islogical);
addParameter(p,'MinBitsForFix',12,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'OutFileBits','',@(s)ischar(s)||isstring(s));
addParameter(p,'ColsPerLineBits',50,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'SaveMsAligned',true,@islogical);
addParameter(p,'OutFileMs','',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
G      = p.Results.Group;
doFix  = p.Results.PolarityFix;
minNb  = p.Results.MinBitsForFix;
CPB    = p.Results.ColsPerLineBits;
saveMs = p.Results.SaveMsAligned;

PI = trk.P_I(:);
N  = numel(PI);
assert(N >= G, '有效毫秒数不足：%d ms < Group=%d。', N, G);

% ========= 第一步：1 ms 判决（仍是按扩频码周期 1ms 的符号）=========
ms_digits_raw = (PI >= 0);       % 逻辑流：1/0
ms_pm         = 2*ms_digits_raw - 1;   % 映射到 ±1，便于求和

% ========= 第二步：bit 同步（在 0..G-1 偏移中找“最像整比特”的切分）=========
best = struct('off',0,'soft',[],'score',-inf,'nbits',0);
for off = 0:G-1
    nbits = floor((N - off)/G);
    if nbits < 5, continue; end
    M = reshape(ms_pm(off+1:off+nbits*G), G, nbits);
    soft = sum(M, 1);                 % 每比特 20ms 软值（±1求和）
    score = sum(abs(soft));           % “越像整比特”绝对和值越大
    if score > best.score
        best.off   = off;
        best.soft  = soft;
        best.score = score;
        best.nbits = nbits;
    end
end
assert(best.nbits >= 5, 'bit 同步失败：可用数据太短或信噪过低。');

% ========= 第三步：按最佳偏移对齐，得到“已同步”的比特 =========
off  = best.off;
nbits= best.nbits;
soft = best.soft(:);                  % 列向量
bits = (soft >= 0);                   % 多数表决成 0/1（未极性修正）

% ========= 第四步：可选整体极性判定（TLM 8-bit 前导码 10001011）=========
info = struct();
info.off = off;            % 比特边界相对 1ms 起点的偏移（0..G-1）
info.nbits = nbits;
prem8 = [1 0 0 0 1 0 1 1]; prem_pm = 2*prem8 - 1;

polarity = 'pos';
corr_pos = NaN; corr_neg = NaN;

if doFix && nbits >= max(minNb, numel(prem8))
    bpm = 2*bits - 1;                 % ±1
    L   = numel(bpm); P = numel(prem_pm);
    corr_pos = -inf; corr_neg = -inf;
    for k = 1:(L - P + 1)
        seg = bpm(k:k+P-1);
        % 正极性
        cpos = sum(seg .* prem_pm);
        if cpos > corr_pos, corr_pos = cpos; end
        % 反极性
        cneg = sum((-seg) .* prem_pm);
        if cneg > corr_neg, corr_neg = cneg; end
    end
    if corr_neg > corr_pos
        bits = ~bits;                 % 整体取反
        soft = -soft;                 % 同步翻转软值，保持一致
        polarity = 'neg';
    end
end

info.polarity = polarity;
info.corr_pos = corr_pos;
info.corr_neg = corr_neg;
info.soft     = soft;                 % 每比特软值（已对齐，极性已统一）

% ========= 第五步：输出到文件 =========
% (a) 导航电文比特（已同步、极性已统一）
if isempty(p.Results.OutFileBits)
    if isempty(prn), prn = 0; end
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    outfile_bits = sprintf('nav_bits_PRN%02d_%s_7dbhz_longtime.txt', prn, stamp);
else
    outfile_bits = char(p.Results.OutFileBits);
end

fid = fopen(outfile_bits,'w'); 
assert(fid>0, '无法创建输出文件：%s', outfile_bits);
try
    for i = 1:CPB:numel(bits)
        j = min(i+CPB-1, numel(bits));
        fprintf(fid, '%s\n', char('0' + bits(i:j).'));
    end
    fclose(fid);
catch ME
    fclose(fid); rethrow(ME);
end

% (b) 可选：另存“已对齐的 1ms 串”（每行正好 20 个 1ms，代表同一比特）
outfile_ms = '';
if saveMs
    ms_used = ms_digits_raw(off+1 : off+nbits*G);   % 与对齐后的比特一致的 1ms 串
    if strcmp(polarity,'neg')
        ms_used = ~ms_used;                         % 与 bits 极性保持一致
    end
    if isempty(p.Results.OutFileMs)
        if isempty(prn), prn = 0; end
        stamp = datestr(now,'yyyymmdd_HHMMSS');
        outfile_ms = sprintf('nav_ms_aligned_PRN%02d_%s_longtime.txt', prn, stamp);
    else
        outfile_ms = char(p.Results.OutFileMs);
    end
    fid2 = fopen(outfile_ms,'w');
    assert(fid2>0, '无法创建输出文件：%s', outfile_ms);
    try
        for k = 1:nbits
            seg = ms_used((k-1)*G+1 : k*G);        % 正好 20 个 1ms
            fprintf(fid2, '%s\n', char('0' + seg.'));
        end
        fclose(fid2);
    catch ME
        fclose(fid2); rethrow(ME);
    end
end

fprintf('Bit 同步完成：off=%d ms | nbits=%d | polarity=%s | 输出比特：%s\n', ...
        off, nbits, polarity, outfile_bits);
if saveMs
    fprintf('同时保存了已对齐的 1ms 串：%s\n', outfile_ms);
end
end

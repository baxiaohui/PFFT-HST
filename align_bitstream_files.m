function [start_idx, stats] = align_bitstream_files(fileA, fileB, varargin)
% Taibin Liu 2025.9.3
%
% 对齐两个二进制文本文件（忽略换行与空白，按整体比特流比较）
% 返回 B 在 A 中的起始下标（1-based）。若无有效匹配则返回 NaN。
%
% 用法：
%   [start_idx, stats] = align_bitstream_files('A.txt','B.txt', ...
%       'MinFrac', 0.95, 'MinOverlap', 100, 'TryInversion', true);

  p = inputParser;
  addParameter(p, 'MinFrac', 0.95, @(x)isnumeric(x)&&isscalar(x)&&x>0&&x<=1);
  addParameter(p, 'MinOverlap', 20, @(x)isnumeric(x)&&isscalar(x)&&x>=1);
  addParameter(p, 'TryInversion', true, @islogical);
  parse(p, varargin{:});
  MinFrac     = p.Results.MinFrac;
  MinOverlap  = p.Results.MinOverlap;
  TryInversion= p.Results.TryInversion;

  % 读文件并提取连续 0/1 比特流
  a = load_bits(fileA);
  b = load_bits(fileB);

  if isempty(a) || isempty(b)
    error('任一文件未包含 0/1 数据。');
  end

  % 候选（可包含极性翻转）
  candidates = {b};
  if TryInversion, candidates{end+1} = ~b; end

  best = struct('offset', NaN, 'overlap', 0, 'matches', 0, 'frac', -inf, 'inv', false);

  % 在 A 上滑动 B（只比较重叠部分）
  for ci = 1:numel(candidates)
      bb = candidates{ci};
      invFlag = (ci > 1);

      % 若 B 比 A 还长，也允许从 A 的起点开始比对（只比较 A 的长度）
      for s = 1:numel(a)
          overlap = min(numel(bb), numel(a) - s + 1);
          if overlap < MinOverlap
              break; % 后面只会更短，提前结束
          end
          % 计算此处的匹配比例
          eq = sum(a(s:s+overlap-1) == bb(1:overlap));
          frac = eq / overlap;

          % 选择更优（优先高比例，其次更长重叠）
          if frac > best.frac || (frac==best.frac && overlap > best.overlap)
              best.offset  = s;
              best.overlap = overlap;
              best.matches = eq;
              best.frac    = frac;
              best.inv     = invFlag;
          end
      end
  end

  if best.frac >= MinFrac && best.overlap >= MinOverlap
      start_idx = best.offset;
  else
      start_idx = NaN;
  end

  stats = struct( ...
      'overlap',     best.overlap, ...
      'matches',     best.matches, ...
      'frac',        best.frac, ...
      'inverted',    best.inv, ...
      'best_offset', best.offset, ...
      'a_len',       numel(a), ...
      'b_len',       numel(b) ...
  );

  if isnan(start_idx)
      fprintf('未找到有效匹配（阈值=%.1f%%, 最佳=%.3f, 重叠=%d, 相等=%d, 翻转=%d）。\n', ...
          100*MinFrac, best.frac, best.overlap, best.matches, best.inv);
  else
      fprintf('有效匹配: 起点=%d, 重叠=%d, 相等=%d, 比例=%.3f, 翻转=%d\n', ...
          start_idx, best.overlap, best.matches, best.frac, best.inv);
  end
end

function bits = load_bits(fname)
% 从文本中提取所有 '0'/'1' 字符，并转换为逻辑数组（0/1）
  txt = fileread(fname);
  raw = txt(txt=='0' | txt=='1'); % 仅保留 0/1
  bits = raw == '1';
end

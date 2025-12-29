function plot_fft_spectrogram_from_mat(matfile, varargin)
% Taibin Liu 2025.9.3
%
% 复现三维谱图（频率×多普勒变化率×幅度），并在频率轴指定位置叠加半透明平面。

% -------- 参数解析 --------
p = inputParser;
addParameter(p,'ShowContour',true,@(x)islogical(x)||ismember(x,[0 1]));
addParameter(p,'ShowPeak',true,@(x)islogical(x)||ismember(x,[0 1]));
addParameter(p,'View',[30 30],@(v)isnumeric(v)&&numel(v)==2);
addParameter(p,'FreqPlanes',[-40 40],@(v)isnumeric(v)&&isvector(v));
addParameter(p,'PlaneAlpha',0.25,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
addParameter(p,'PlaneColor',[1 0 0],@(c)isnumeric(c)&&isvector(c)&&(numel(c)==3));
addParameter(p,'PlaneToBottom',true,@(x)islogical(x)||ismember(x,[0 1]));
parse(p,varargin{:});
showContour = logical(p.Results.ShowContour);
showPeak    = logical(p.Results.ShowPeak);
viewAng     = p.Results.View;
freqPlanes  = p.Results.FreqPlanes(:).';
planeAlpha  = p.Results.PlaneAlpha;
planeColor  = p.Results.PlaneColor(:).';
planeToBottom = logical(p.Results.PlaneToBottom);

assert(exist(matfile,'file')==2, '找不到文件：%s', matfile);
data = load(matfile);

% -------- 识别三种可能的存储格式并取出 S --------
S = [];
if isfield(data,'S') && isstruct(data.S) && isfield(data.S,'A') && isfield(data.S,'axes')
    % 情况1：S 直接存在
    S = data.S;
elseif isfield(data,'trk') && isstruct(data.trk) && isfield(data.trk,'fft_spec')
    % 情况3：整个 trk 被保存，且 trk.fft_spec 存在
    S = data.trk.fft_spec;
elseif all(isfield(data, {'freq_axis_Hz','doppler_axis','Amp_rows'}))
    % 情况2：自定义轴+矩阵
    S.A = data.Amp_rows;
    S.axes = struct('freq_Hz', data.freq_axis_Hz, ...
                    'fdot_Hzps', data.doppler_axis(:), ...
                    'binw_Hz', [], 't_mid_s', getfield_safe(data,'t_mid_s',[]));
    if isfield(data,'peak'), S.peak = data.peak; end
else
    error('未识别的 .mat 内容：需要 S / trk.fft_spec 或 freq_axis_Hz+doppler_axis+Amp_rows');
end

% -------- 基本检查与轴整理 --------
A = S.A;
assert(~isempty(A) && isnumeric(A), '谱矩阵 A 为空或非法。');

freq_Hz = S.axes.freq_Hz;   % 频率轴（与 fftshift 对齐）
fdot    = S.axes.fdot_Hzps; % 多普勒变化率轴
t_mid_s = getfield_safe(S.axes,'t_mid_s',[]);

freq_Hz = freq_Hz(:).'; % 行向量
fdot    = fdot(:);      % 列向量

assert(size(A,1)==numel(fdot) && size(A,2)==numel(freq_Hz), ...
    'A 尺寸与坐标轴不符：size(A)=[%d %d], |fdot|=%d, |freq|=%d', ...
     size(A,1), size(A,2), numel(fdot), numel(freq_Hz));

% -------- 绘制主图 --------
[F, D] = meshgrid(freq_Hz, fdot);
figure('Color','w','Position',[80 80 960 600], 'Name','FFT spectrogram (replot from .mat)');

hSurf = surf(F, D, A, 'EdgeColor','none');
shading interp; hold on; colorbar; colormap parula;
xlabel('Frequency (Hz)'); ylabel('Doppler rate (Hz/s)'); zlabel('Signal amplitude');

view(viewAng(1), viewAng(2));

if showContour
    contour3(F, D, A, 12, 'k', 'LineWidth', 0.6);
end

if showPeak && isfield(S,'peak') && all(isfield(S.peak,{'f_Hz','fdot_Hzps','amp'}))
    plot3(S.peak.f_Hz, S.peak.fdot_Hzps, S.peak.amp, ...
          'ro', 'MarkerSize',8, 'MarkerFaceColor','r');
    txt = sprintf('  Frequency = %.4f Hz  Doppler rate = %.4f Hz/s  Amplitude = %.4f', ...
                  S.peak.f_Hz, S.peak.fdot_Hzps, S.peak.amp);
    text(S.peak.f_Hz, S.peak.fdot_Hzps, S.peak.amp, txt, ...
         'Color','r','FontSize',10,'HorizontalAlignment','left','VerticalAlignment','bottom');
end

% -------- 在频率轴指定位置叠加半透明垂直平面（X=常数面） --------
if ~isempty(freqPlanes)
    % 计算当前 Z/Y 范围，使平面充满可视范围
    % 用数据范围比用 zlim/ylim 更稳
    zmin = min(A(:));
    zmax = max(A(:));
    if ~isfinite(zmin) || ~isfinite(zmax) || zmin==zmax
        zlim_now = zlim; zmin = zlim_now(1); zmax = zlim_now(2);
    end
    yv = fdot;                             % 沿多普勒率方向取现有采样更贴合
    zv = linspace(zmin, zmax, 80);         % Z 方向细分以平滑
    [Yp, Zp] = meshgrid(yv, zv);

    % 限定只在频率轴范围内画平面，并按颜色/透明度绘制
    fmin = min(freq_Hz); fmax = max(freq_Hz);
    for x0 = freqPlanes
        if x0 < fmin || x0 > fmax
            warning('FreqPlanes: 值 %.3f Hz 超出频率轴范围 [%.3f, %.3f]，已跳过。', x0, fmin, fmax);
            continue;
        end
        Xp = x0 * ones(size(Yp));
        hp = surf(Xp, Yp, Zp, ...
            'FaceColor', planeColor, ...
            'FaceAlpha', planeAlpha, ...
            'EdgeColor', 'none', ...
            'DisplayName', sprintf('Plane @ %.3f Hz', x0));
        % 可选：把平面压到最底层，避免遮挡主面
        if planeToBottom && exist('uistack','file')==2
            uistack(hp,'bottom');
        end
    end
end

hold off;

% -------- 可选：如果 mat 里有抓屏图，也给个对照窗口 --------
if isfield(S,'fig_rgb') && ~isempty(S.fig_rgb)
    figure('Color','w','Position',[1060 80 560 560], 'Name','Saved figure snapshot');
    image(S.fig_rgb); axis image off; title('fig\_rgb snapshot (saved at tracking time)');
end

end

% ===== 工具：安全取字段 =====
function v = getfield_safe(S, name, defaultv)
if isfield(S, name), v = S.(name); else, v = defaultv; end
end

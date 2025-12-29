function plot_pr_from_mat(matfile)
% Taibin Liu 2025.9.3
%
% plot_pr_from_mat  从 trk_add_pseudorange 保存的 .mat 画伪距&三差&误差序列

    if nargin < 1
        [f,p] = uigetfile('*.mat','选择 pseudorange MAT 文件');
        if isequal(f,0), return; end
        matfile = fullfile(p,f);
    end

    S = load(matfile);
    if ~isfield(S,'PR')
        error('文件 %s 中不含 PR 结构体。', matfile);
    end
    PR = S.PR;

    % --------------------------
    % 判断是 UseWindowOnly 还是 full/win 结构
    % --------------------------
    if isfield(PR,'full')
        % ==== 情况 1：UseWindowOnly = false ====
        F = PR.full;

        % 1) 全时长：伪距 + 三差
        figure('Color','w','Name',sprintf('Pseudorange & Triple diff - FULL (%s)', matfile));
        subplot(2,1,1);
        plot(F.t_rx_s, F.rho_obs_m/1e3, 'LineWidth',1.1);
        grid on;
        xlabel('t_{rx} (s)');
        ylabel('\rho^{obs} (km)');
        title('Pseudorange (full)');

        subplot(2,1,2);
        plot(F.t_d3_s, F.d3_m, 'LineWidth',1.1); hold on;
        yline(0,'k:');
        grid on; hold off;
        if isfield(F,'sigma_m')
            sig = F.sigma_m;
        else
            sig = NaN;
        end
        xlabel('t_{rx} (s)');
        ylabel('\Delta^3\rho (m)');
        title(sprintf('Triple diff (full), \\sigma_\\rho = %.3f m', sig));

        % 2) 全时长：伪距误差序列
        if isfield(F,'sigma_seq_m') && ~isempty(F.sigma_seq_m)
            figure('Color','w','Name',sprintf('Pseudorange error - FULL (%s)', matfile));
            plot(F.sigma_t_s, F.sigma_seq_m, 'LineWidth',1.2);
            grid on;
            xlabel('t_{rx} (s)');
            ylabel('\sigma_\rho (m)');
            title(sprintf('Pseudorange error (full), winN=%d, stride=%d', ...
                  getfield_safe(F,'TDiffPerErr',NaN), ...
                  getfield_safe(F,'ErrStride',NaN)));
        end

        % 3) 若有窗口结果 PR.win，再画一组
        if isfield(PR,'win')
            W = PR.win;
            figure('Color','w','Name',sprintf('Pseudorange & Triple diff - WINDOW (%s)', matfile));
            subplot(2,1,1);
            plot(W.t_rx_s, W.rho_obs_m/1e3, 'LineWidth',1.1);
            grid on;
            xlabel('t_{rx} (s)');
            ylabel('\rho^{obs} (km)');
            title(sprintf('Pseudorange (window %.1f–%.1f s)', ...
                  W.t_rx_s(1), W.t_rx_s(end)));

            subplot(2,1,2);
            plot(W.t_d3_s, W.d3_m, 'LineWidth',1.1); hold on;
            yline(0,'k:');
            grid on; hold off;
            xlabel('t_{rx} (s)');
            ylabel('\Delta^3\rho (m)');
            title(sprintf('Triple diff (window), \\sigma_\\rho = %.3f m', W.sigma_m));

            if isfield(W,'sigma_seq_m') && ~isempty(W.sigma_seq_m)
                figure('Color','w','Name',sprintf('Pseudorange error - WINDOW (%s)', matfile));
                plot(W.sigma_t_s, W.sigma_seq_m, 'LineWidth',1.2);
                grid on;
                xlabel('t_{rx} (s)');
                ylabel('\sigma_\rho (m)');
                title(sprintf('Pseudorange error (window), winN=%d, stride=%d', ...
                      getfield_safe(W,'TDiffPerErr',NaN), ...
                      getfield_safe(W,'ErrStride',NaN)));
            end
        end

    else
        % ==== 情况 2：UseWindowOnly = true ====
        % 直接把 PR 当成窗口结果来画
        figure('Color','w','Name',sprintf('Pseudorange & Triple diff (window-only) - %s', matfile));
        subplot(2,1,1);
        plot(PR.t_rx_s, PR.rho_obs_m/1e3, 'LineWidth',1.1);
        grid on;
        xlabel('t_{rx} (s)');
        ylabel('\rho^{obs} (km)');
        title(sprintf('Pseudorange (%.1f–%.1f s)', PR.t_rx_s(1), PR.t_rx_s(end)));

        subplot(2,1,2);
        plot(PR.t_d3_s, PR.d3_m, 'LineWidth',1.1); hold on;
        yline(0,'k:');
        grid on; hold off;
        xlabel('t_{rx} (s)');
        ylabel('\Delta^3\rho (m)');
        title(sprintf('Triple diff, \\sigma_\\rho = %.3f m', PR.sigma_m));

        if isfield(PR,'sigma_seq_m') && ~isempty(PR.sigma_seq_m)
            figure('Color','w','Name',sprintf('Pseudorange error (window-only) - %s', matfile));
            plot(PR.sigma_t_s, PR.sigma_seq_m, 'LineWidth',1.2);
            grid on;
            xlabel('t_{rx} (s)');
            ylabel('\sigma_\rho (m)');
            title(sprintf('Pseudorange error (window), winN=%d, stride=%d', ...
                  getfield_safe(PR,'TDiffPerErr',NaN), ...
                  getfield_safe(PR,'ErrStride',NaN)));
        end
    end
end

function v = getfield_safe(S, name, default)
    if isfield(S,name)
        v = S.(name);
    else
        v = default;
    end
end

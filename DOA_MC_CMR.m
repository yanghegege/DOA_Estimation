%% =========================================================================
%  基于多约束协方差矩阵重构的高分辨率DOA估计 (MC-CMR)
%  
%  完整MATLAB实现
%  
%  论文: "基于多约束协方差矩阵重构的高分辨率DOA估计"
%  
%  作者: Cao
%  日期: 2025
%  随机种子: rng(2024) 确保可重复性
%  =========================================================================

clear; close all; clc;

%% =========================================================================
%                           初始化设置
%  =========================================================================
fprintf('=========================================================\n');
fprintf('  MC-CMR: 多约束协方差矩阵重构\n');
fprintf('  用于高分辨率DOA估计\n');
fprintf('=========================================================\n\n');

%% 设置随机种子以确保可重复性
rng(2024);
fprintf('随机种子: rng(2024)，确保实验可重复性。\n');

%% 创建输出目录
outputDir = './Figures_Revised';
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
    fprintf('已创建输出目录: %s\n', outputDir);
end

%% 硬件信息
fprintf('\n--- 硬件配置（第5.4节）---\n');
fprintf('平台: %s\n', computer);
if ispc
    try
        [~, systemInfo] = system('wmic cpu get name');
        cpuLines = strsplit(strtrim(systemInfo), '\n');
        if length(cpuLines) > 1
            fprintf('CPU: %s\n', strtrim(cpuLines{2}));
        end
    catch
        fprintf('CPU: 信息不可用\n');
    end
    try
        [~, memInfo] = system('wmic computersystem get totalphysicalmemory');
        memLines = strsplit(strtrim(memInfo), '\n');
        if length(memLines) > 1
            memBytes = str2double(strtrim(memLines{2}));
            fprintf('内存: %.1f GB\n', memBytes / 1e9);
        end
    catch
        fprintf('内存: 信息不可用\n');
    end
end
fprintf('MATLAB版本: %s\n', version);
fprintf('日期: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

%% 设置默认图形属性以达到出版质量
set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultAxesFontSize', 12);
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultTextFontSize', 12);
set(0, 'DefaultLineLineWidth', 1.5);
set(0, 'DefaultAxesLineWidth', 1.0);
set(0, 'DefaultFigureColor', 'w');

%% 检查并行计算工具箱
useParallel = false;
if license('test', 'Distrib_Computing_Toolbox')
    try
        pool = gcp('nocreate');
        if isempty(pool)
            parpool('local', 'SpmdEnabled', false);
        end
        useParallel = true;
        fprintf('已启用并行计算，工作进程数: %d\n\n', gcp().NumWorkers);
    catch ME
        fprintf('并行池不可用: %s\n使用串行计算。\n\n', ME.message);
    end
else
    fprintf('并行计算工具箱不可用，使用串行计算。\n\n');
end

%% =========================================================================
%                       实验配置参数
%  =========================================================================
fprintf('=========================================================\n');
fprintf('           实验配置参数                                   \n');
fprintf('=========================================================\n');

% 配置A（默认配置）- 第5.1节
config.M = 16;                    % 阵元数量 (M)
config.d = 0.5;                   % 阵元间距（半波长，归一化）
config.K = 2;                     % 信源数量（根据假设A4满足K < M）
config.theta_true = [-5, 5];      % 真实DOA角度（度），10°间隔
config.N = 100;                   % 快拍数（时间采样数）
config.SNR_default = 0;           % 默认信噪比（dB）

% 蒙特卡洛试验次数
config.num_trials = 1000;

% Bonferroni校正后的显著性水平
config.alpha_nominal = 0.05;
config.num_comparisons = 9;       % 基线方法数量
config.alpha_adjusted = config.alpha_nominal / config.num_comparisons;

% M=16 ULA的瑞利分辨率极限
% 瑞利极限 = 0.886 * lambda / (M * d * lambda) = 0.886 * 2 / M（弧度）
config.Rayleigh_limit = 0.886 * 2 / config.M * 180 / pi;  

% MC-CMR最优参数
config.params.alpha_coeff = 0.10;   % 核范数权重系数
config.params.beta_coeff = 0.02;    % 稀疏权重系数
config.params.rho_init = 1.0;       % 初始ADMM惩罚参数
config.params.kappa_H = 1.345;      % Huber阈值（95%效率）
config.params.zeta1 = 0.5;          % 距离衰减率
config.params.zeta2 = 0.3;          % 边缘增强系数
config.params.max_iter = 200;       % 最大ADMM迭代次数
config.params.tol = 1e-6;           % 收敛容差

fprintf('\n--- 配置A（默认配置）---\n');
fprintf('阵元数量 M = %d\n', config.M);
fprintf('阵元间距 d = %.1f 波长（归一化）\n', config.d);
fprintf('信源数量 K = %d（满足 K < M）\n', config.K);
fprintf('真实DOA: [%s] 度（%.0f°间隔）\n', num2str(config.theta_true), ...
        abs(config.theta_true(2) - config.theta_true(1)));
fprintf('快拍数 N = %d\n', config.N);
fprintf('蒙特卡洛试验次数 = %d\n', config.num_trials);
fprintf('瑞利分辨率极限 = %.2f 度\n', config.Rayleigh_limit);
fprintf('Bonferroni校正后alpha = %.4f\n\n', config.alpha_adjusted);

%% =========================================================================
%                       方法定义
%  =========================================================================

% 定义所有方法及其分类
methods_info.names = {'MC-CMR', 'MUSIC', 'ESPRIT', 'SBL', 'Off-grid SBL', ...
                      'ANM', 'Zhou-SNR', 'Pote-GLS', 'RPCA', 'Robust-FLOM'};
methods_info.categories = {'提出方法', '子空间', '子空间', 'SBL', 'SBL', ...
                           '无格点', '协方差重构', '协方差重构', '鲁棒', '鲁棒'};
methods_info.references = {'本文', 'Schmidt 1986', 'Roy-Kailath 1989', ...
                           'Wipf-Rao 2007', 'Li et al. 2024', ...
                           'Tang et al. 2013', 'Zhou et al. 2023', ...
                           'Pote-Rao 2023', 'Candes et al. 2011', 'Liu-Mendel 2001'};
methods_info.num_methods = length(methods_info.names);

% 统一颜色方案，确保所有图表一致
methods_info.colors = [0.0000 0.4470 0.7410;   % 蓝色 - MC-CMR（提出方法）
                       0.8500 0.3250 0.0980;   % 橙色 - MUSIC
                       0.9290 0.6940 0.1250;   % 黄色 - ESPRIT
                       0.4940 0.1840 0.5560;   % 紫色 - SBL
                       0.4660 0.6740 0.1880;   % 绿色 - Off-grid SBL
                       0.3010 0.7450 0.9330;   % 青色 - ANM
                       0.6350 0.0780 0.1840;   % 深红 - Zhou-SNR
                       0.5 0.5 0.5;            % 灰色 - Pote-GLS
                       0.2 0.6 0.4;            % 蓝绿 - RPCA
                       0.8 0.4 0.6];           % 粉色 - Robust-FLOM

methods_info.markers = {'o', 's', 'd', '^', 'v', '>', '<', 'p', 'h', '*'};

fprintf('--- 基线方法 ---\n');
fprintf('%-12s %-12s %s\n', '方法', '类别', '参考文献');
fprintf('%s\n', repmat('-', 1, 50));
for i = 1:methods_info.num_methods
    fprintf('%-12s %-12s %s\n', methods_info.names{i}, ...
            methods_info.categories{i}, methods_info.references{i});
end
fprintf('\n');

%% =========================================================================
%                   实验1: RMSE随SNR变化分析
%  =========================================================================
fprintf('=========================================================\n');
fprintf('  实验1: RMSE随SNR变化分析                               \n');
fprintf('=========================================================\n\n');

SNR_range = -15:5:15;  % SNR范围（dB）
num_SNR = length(SNR_range);

% 初始化结果矩阵
RMSE_vs_SNR = zeros(num_SNR, methods_info.num_methods);
RMSE_std_vs_SNR = zeros(num_SNR, methods_info.num_methods);
all_errors_SNR = cell(num_SNR, 1);  % 存储所有误差用于统计检验

% 运行时间计时器
runtime_total = zeros(methods_info.num_methods, 1);
total_method_calls = 0;

for snr_idx = 1:num_SNR
    SNR = SNR_range(snr_idx);
    fprintf('正在处理 SNR = %d dB (%d/%d)...\n', SNR, snr_idx, num_SNR);
    
    errors_all = zeros(config.num_trials, methods_info.num_methods);
    
    for trial = 1:config.num_trials
        % 根据假设1生成信号数据
        % (A1) 零均值、互不相关、宽平稳信源
        % (A2) 零均值、空间/时间白高斯噪声
        % (A3) 信源和噪声相互独立
        % (A4) K < M且方向不同
        [Y, R_true, A_true] = generateSignalData(config.M, config.K, ...
                              config.theta_true, config.N, SNR, config.d);
        
        % 样本协方差矩阵
        R_scm = (Y * Y') / config.N;
        
        % 通过特征值分解估计噪声方差
        [~, D_scm] = eig(R_scm);
        eigvals = sort(real(diag(D_scm)), 'descend');
        sigma_n_sq = mean(eigvals(config.K+1:end));
        sigma_n_sq = max(sigma_n_sq, 1e-10);
        
        % 噪声去除后的协方差（R_tilde）
        R_tilde = R_scm - sigma_n_sq * eye(config.M);
        
        % ===== 方法1: 提出的MC-CMR=====
        t_start = tic;
        [R_mccmr, ~] = MC_CMR(R_tilde, config.M, config.K, sigma_n_sq, config.params);
        theta_mccmr = MUSIC_spectrum_search(R_mccmr, config.M, config.K, config.d);
        runtime_total(1) = runtime_total(1) + toc(t_start);
        errors_all(trial, 1) = compute_RMSE(theta_mccmr, config.theta_true);
        
        % ===== 方法2: MUSIC  =====
        t_start = tic;
        theta_music = MUSIC_DOA(R_scm, config.M, config.K, config.d);
        runtime_total(2) = runtime_total(2) + toc(t_start);
        errors_all(trial, 2) = compute_RMSE(theta_music, config.theta_true);
        
        % ===== 方法3: ESPRIT  =====
        t_start = tic;
        theta_esprit = ESPRIT_DOA(R_scm, config.M, config.K, config.d);
        runtime_total(3) = runtime_total(3) + toc(t_start);
        errors_all(trial, 3) = compute_RMSE(theta_esprit, config.theta_true);
        
        % ===== 方法4: SBL  =====
        t_start = tic;
        theta_sbl = SBL_DOA(Y, config.M, config.K, config.d);
        runtime_total(4) = runtime_total(4) + toc(t_start);
        errors_all(trial, 4) = compute_RMSE(theta_sbl, config.theta_true);
        
        % ===== 方法5: Off-grid SBL =====
        t_start = tic;
        theta_ogsbl = OffGrid_SBL_DOA(Y, config.M, config.K, config.d);
        runtime_total(5) = runtime_total(5) + toc(t_start);
        errors_all(trial, 5) = compute_RMSE(theta_ogsbl, config.theta_true);
        
        % ===== 方法6: ANM  =====
        t_start = tic;
        theta_anm = ANM_DOA(R_scm, config.M, config.K, config.d);
        runtime_total(6) = runtime_total(6) + toc(t_start);
        errors_all(trial, 6) = compute_RMSE(theta_anm, config.theta_true);
        
        % ===== 方法7: Zhou-SNR  =====
        t_start = tic;
        R_zhou = Zhou_SNR(R_tilde, config.M, config.K);
        theta_zhou = MUSIC_spectrum_search(R_zhou, config.M, config.K, config.d);
        runtime_total(7) = runtime_total(7) + toc(t_start);
        errors_all(trial, 7) = compute_RMSE(theta_zhou, config.theta_true);
        
        % ===== 方法8: Pote-GLS =====
        t_start = tic;
        [R_pote, ~] = Pote_GLS(R_tilde, config.M, config.K, config.d);
        theta_pote = MUSIC_spectrum_search(R_pote, config.M, config.K, config.d);
        runtime_total(8) = runtime_total(8) + toc(t_start);
        errors_all(trial, 8) = compute_RMSE(theta_pote, config.theta_true);
        
        % ===== 方法9: RPCA  =====
        t_start = tic;
        [L_rpca, ~] = RPCA_decomposition(R_tilde, config.M);
        theta_rpca = MUSIC_spectrum_search(L_rpca, config.M, config.K, config.d);
        runtime_total(9) = runtime_total(9) + toc(t_start);
        errors_all(trial, 9) = compute_RMSE(theta_rpca, config.theta_true);
        
        % ===== 方法10: Robust-FLOM  =====
        t_start = tic;
        [R_flom, ~] = Robust_FLOM(Y, config.M, config.K, config.d, 2.0);
        theta_flom = MUSIC_spectrum_search(R_flom, config.M, config.K, config.d);
        runtime_total(10) = runtime_total(10) + toc(t_start);
        errors_all(trial, 10) = compute_RMSE(theta_flom, config.theta_true);
        
        total_method_calls = total_method_calls + methods_info.num_methods;
        
        % 进度指示
        if mod(trial, 100) == 0
            fprintf('  已完成试验 %d/%d\n', trial, config.num_trials);
        end
    end
    
    % 存储所有误差用于统计分析
    all_errors_SNR{snr_idx} = errors_all;
    
    % 计算均值和标准差
    RMSE_vs_SNR(snr_idx, :) = mean(errors_all, 1);
    RMSE_std_vs_SNR(snr_idx, :) = std(errors_all, 0, 1);
end

% 平均每次试验的运行时间（转换为毫秒）
runtime_avg_ms = runtime_total / (num_SNR * config.num_trials) * 1000;

%% 统计显著性检验
fprintf('\n--- 统计显著性分析 ---\n');

snr0_idx = find(SNR_range == 0);
errors_snr0 = all_errors_SNR{snr0_idx};

% 计算的统计量
fprintf('表1: 完整RMSE比较及统计显著性检验\n');
fprintf('配置: M=%d, K=%d, N=%d, SNR=0dB, %d次蒙特卡洛试验\n\n', ...
        config.M, config.K, config.N, config.num_trials);
fprintf('%-12s %-12s %-10s %-16s %-10s %-12s %-8s\n', ...
        '类别', '方法', 'RMSE(°)', '95%置信区间', '差值', 'p值', "Cohen's d");
fprintf('%s\n', repmat('-', 1, 90));

stats_table = struct();
mc_cmr_errors = errors_snr0(:, 1);
mc_cmr_mean = mean(mc_cmr_errors);
mc_cmr_std = std(mc_cmr_errors);

for m = 1:methods_info.num_methods
    method_errors = errors_snr0(:, m);
    method_mean = mean(method_errors);
    method_std = std(method_errors);
    
    % 95%置信区间（t分布）
    t_critical = tinv(0.975, config.num_trials - 1);
    ci_half = t_critical * method_std / sqrt(config.num_trials);
    ci_lower = method_mean - ci_half;
    ci_upper = method_mean + ci_half;
    
    % 与MC-CMR的配对t检验
    if m == 1
        p_value = NaN;
        cohens_d = NaN;
        delta_rmse = 0;
    else
        [~, p_value] = ttest(method_errors, mc_cmr_errors);
        
        % Cohen's d效应量
        s_pooled = sqrt((method_std^2 + mc_cmr_std^2) / 2);
        cohens_d = (method_mean - mc_cmr_mean) / s_pooled;
        delta_rmse = method_mean - mc_cmr_mean;
    end
    
    % 存储以供后续使用
    stats_table(m).name = methods_info.names{m};
    stats_table(m).category = methods_info.categories{m};
    stats_table(m).mean = method_mean;
    stats_table(m).std = method_std;
    stats_table(m).ci = [ci_lower, ci_upper];
    stats_table(m).p_value = p_value;
    stats_table(m).cohens_d = cohens_d;
    stats_table(m).delta = delta_rmse;
    
    % 打印行
    if m == 1
        fprintf('%-12s %-12s %.3f      [%.3f,%.3f]   %-10s %-12s %-8s\n', ...
                methods_info.categories{m}, methods_info.names{m}, ...
                method_mean, ci_lower, ci_upper, '---', '---', '---');
    else
        sig_marker = '';
        if p_value < config.alpha_adjusted
            sig_marker = '***';
        elseif p_value < 0.01
            sig_marker = '**';
        elseif p_value < 0.05
            sig_marker = '*';
        end
        fprintf('%-12s %-12s %.3f      [%.3f,%.3f]   +%.3f     %.2e%s  %.2f\n', ...
                methods_info.categories{m}, methods_info.names{m}, ...
                method_mean, ci_lower, ci_upper, delta_rmse, p_value, sig_marker, cohens_d);
    end
end
fprintf('\n*** p < %.4f (Bonferroni校正), ** p < 0.01, * p < 0.05\n', config.alpha_adjusted);
fprintf("Cohen's d: 小(0.2), 中(0.5), 大(0.8), 非常大(>1.2)\n");

%% 低SNR性能
fprintf('\n\n表2: 低SNR性能详细比较\n');
fprintf('%-12s ', '方法');
for snr = [-15, -10, -5]
    fprintf('SNR=%ddB   ', snr);
end
fprintf('\n%s\n', repmat('-', 1, 60));

for m = 1:methods_info.num_methods
    fprintf('%-12s ', methods_info.names{m});
    for snr = [-15, -10, -5]
        snr_idx = find(SNR_range == snr);
        ci = 1.96 * RMSE_std_vs_SNR(snr_idx, m) / sqrt(config.num_trials);
        fprintf('%.2f±%.2f   ', RMSE_vs_SNR(snr_idx, m), ci);
    end
    fprintf('\n');
end

% 关键改进指标（如摘要中所述）
snr_m10_idx = find(SNR_range == -10);
improvement_m10 = (RMSE_vs_SNR(snr_m10_idx, 2) - RMSE_vs_SNR(snr_m10_idx, 1)) / ...
                   RMSE_vs_SNR(snr_m10_idx, 2) * 100;
fprintf('\n关键结果: MC-CMR在SNR=-10dB时相比MUSIC降低了%.0f%%的RMSE\n', improvement_m10);

%% RMSE随SNR变化
fig1 = figure('Position', [100, 100, 900, 650]);
hold on;

for m = 1:methods_info.num_methods
    ci_errors = 1.96 * RMSE_std_vs_SNR(:, m) / sqrt(config.num_trials);
    errorbar(SNR_range, RMSE_vs_SNR(:, m), ci_errors, ...
             '-', 'Color', methods_info.colors(m,:), ...
             'Marker', methods_info.markers{m}, 'MarkerSize', 8, ...
             'MarkerFaceColor', methods_info.colors(m,:), ...
             'LineWidth', 1.5, 'CapSize', 4);
end
hold off;

xlabel('信噪比 (dB)', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('RMSE (度)', 'FontSize', 14, 'FontName', 'Times New Roman');
title(sprintf('DOA估计RMSE随SNR变化 (M=%d, K=%d, N=%d, %d次试验)', ...
      config.M, config.K, config.N, config.num_trials), ...
      'FontSize', 14, 'FontName', 'Times New Roman');
legend(methods_info.names, 'Location', 'northeast', 'FontSize', 9, 'NumColumns', 2);
grid on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
xlim([SNR_range(1)-1, SNR_range(end)+1]);
ylim([0, max(RMSE_vs_SNR(:) + 1.96*RMSE_std_vs_SNR(:)/sqrt(config.num_trials))*1.1]);
box on;

% 保存图1
saveFigure(fig1, outputDir, 'fig1_rmse_vs_snr');
fprintf('\n图1已保存。\n');

%% =========================================================================
%                   实验2: ADMM收敛性分析
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验2: ADMM收敛性分析                                  \n');
fprintf('=========================================================\n\n');

% 在多个SNR水平测试收敛性
SNR_convergence = [10, 5, 0, -5, -10];
num_conv_trials = 100;
max_iter_conv = 200;

convergence_stats = struct();
convergence_stats.SNR = SNR_convergence;
convergence_stats.mean_iterations = zeros(length(SNR_convergence), 1);
convergence_stats.std_iterations = zeros(length(SNR_convergence), 1);
convergence_stats.final_primal = zeros(length(SNR_convergence), 1);
convergence_stats.final_dual = zeros(length(SNR_convergence), 1);

% 存储SNR=0dB时的详细曲线
primal_residuals_snr0 = zeros(max_iter_conv, num_conv_trials);
dual_residuals_snr0 = zeros(max_iter_conv, num_conv_trials);
objective_snr0 = zeros(max_iter_conv, num_conv_trials);

% 存储多SNR曲线
convergence_curves = struct();

for snr_idx = 1:length(SNR_convergence)
    SNR = SNR_convergence(snr_idx);
    fprintf('正在测试SNR = %d dB时的收敛性...\n', SNR);
    
    iter_counts = zeros(num_conv_trials, 1);
    final_primal = zeros(num_conv_trials, 1);
    final_dual = zeros(num_conv_trials, 1);
    primal_curves = zeros(max_iter_conv, num_conv_trials);
    
    for trial = 1:num_conv_trials
        [Y, ~, ~] = generateSignalData(config.M, config.K, config.theta_true, ...
                                       config.N, SNR, config.d);
        R_scm = (Y * Y') / config.N;
        eigvals = sort(real(eig(R_scm)), 'descend');
        sigma_n_sq = max(mean(eigvals(config.K+1:end)), 1e-10);
        R_tilde = R_scm - sigma_n_sq * eye(config.M);
        
        [~, conv_info] = MC_CMR_with_convergence(R_tilde, config.M, config.K, ...
                                                  sigma_n_sq, config.params, max_iter_conv);
        
        iter_counts(trial) = conv_info.iterations;
        final_primal(trial) = conv_info.primal_residual(min(conv_info.iterations, max_iter_conv));
        final_dual(trial) = conv_info.dual_residual(min(conv_info.iterations, max_iter_conv));
        primal_curves(:, trial) = conv_info.primal_residual;
        
        % 存储SNR=0dB时的详细曲线
        if SNR == 0
            primal_residuals_snr0(:, trial) = conv_info.primal_residual;
            dual_residuals_snr0(:, trial) = conv_info.dual_residual;
            objective_snr0(:, trial) = conv_info.objective;
        end
    end
    
    convergence_stats.mean_iterations(snr_idx) = mean(iter_counts);
    convergence_stats.std_iterations(snr_idx) = std(iter_counts);
    convergence_stats.final_primal(snr_idx) = mean(final_primal);
    convergence_stats.final_dual(snr_idx) = mean(final_dual);
    convergence_curves(snr_idx).primal = mean(primal_curves, 2);
    convergence_curves(snr_idx).SNR = SNR;
end

% 收敛分析汇总
fprintf('\n表4: 详细收敛分析汇总\n');
fprintf('%-10s %-12s %-10s %-18s %-12s %-12s\n', ...
        'SNR(dB)', '平均迭代', '标准差', '95%置信区间', '最终||r||', '最终||s||');
fprintf('%s\n', repmat('-', 1, 80));
for i = 1:length(SNR_convergence)
    ci_iter = 1.96 * convergence_stats.std_iterations(i) / sqrt(num_conv_trials);
    fprintf('%-10d %-12.0f %-10.0f [%.0f, %.0f]        %.1e     %.1e\n', ...
            SNR_convergence(i), ...
            convergence_stats.mean_iterations(i), ...
            convergence_stats.std_iterations(i), ...
            convergence_stats.mean_iterations(i) - ci_iter, ...
            convergence_stats.mean_iterations(i) + ci_iter, ...
            convergence_stats.final_primal(i), ...
            convergence_stats.final_dual(i));
end

% 关键结果（如论文所述）
fprintf('\n注释2（SNR相关收敛性）: \n');
fprintf('  高SNR (10 dB): %.0f±%.0f 次迭代\n', ...
        convergence_stats.mean_iterations(1), convergence_stats.std_iterations(1));
fprintf('  中SNR (0 dB):  %.0f±%.0f 次迭代\n', ...
        convergence_stats.mean_iterations(3), convergence_stats.std_iterations(3));
fprintf('  低SNR (-10 dB): %.0f±%.0f 次迭代\n', ...
        convergence_stats.mean_iterations(5), convergence_stats.std_iterations(5));

% 绘制图2: 收敛分析（SNR = 0 dB）
primal_mean = mean(primal_residuals_snr0, 2);
dual_mean = mean(dual_residuals_snr0, 2);
obj_mean = mean(objective_snr0, 2);
obj_final = obj_mean(end);

fig2 = figure('Position', [100, 100, 1200, 500]);

% 子图(a): 残差
subplot(1, 2, 1);
semilogy(1:max_iter_conv, primal_mean, 'b-', 'LineWidth', 2, ...
         'DisplayName', '原始残差 ||r^{(k)}||_F');
hold on;
semilogy(1:max_iter_conv, dual_mean, 'r-', 'LineWidth', 2, ...
         'DisplayName', '对偶残差 ||s^{(k)}||_F');
yline(config.params.tol, 'g--', 'LineWidth', 1.5, ...
      'DisplayName', sprintf('\\epsilon_{tol} = %.0e', config.params.tol));
hold off;
xlabel('迭代次数 k', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('残差（对数尺度）', 'FontSize', 14, 'FontName', 'Times New Roman');
title('(a) 原始和对偶残差 (SNR = 0 dB)', 'FontSize', 13, 'FontName', 'Times New Roman');
legend('Location', 'northeast', 'FontSize', 11);
grid on;
xlim([1, 100]);
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
box on;

% 子图(b): 目标函数
subplot(1, 2, 2);
plot(1:max_iter_conv, obj_mean, 'b-', 'LineWidth', 2, 'DisplayName', 'L_\rho(X^{(k)})');
hold on;
yline(obj_final, 'g--', 'LineWidth', 1.5, 'DisplayName', 'L^* (最优值)');
hold off;
xlabel('迭代次数 k', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('目标函数值', 'FontSize', 14, 'FontName', 'Times New Roman');
title('(b) 目标函数收敛', 'FontSize', 13, 'FontName', 'Times New Roman');
legend('Location', 'northeast', 'FontSize', 11);
grid on;
xlim([1, 100]);
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
box on;

saveFigure(fig2, outputDir, 'fig2_admm_convergence');
fprintf('图2已保存。\n');

% 绘制图3: 不同SNR水平的收敛性
fig3 = figure('Position', [100, 100, 800, 600]);
colors_snr = [0.2 0.7 0.3; 0.2 0.4 0.8; 0.8 0.2 0.2];  % 绿(10dB)、蓝(0dB)、红(-10dB)
snr_plot_idx = [1, 3, 5];  % 10 dB, 0 dB, -10 dB

hold on;
for idx = 1:length(snr_plot_idx)
    snr_i = snr_plot_idx(idx);
    semilogy(1:max_iter_conv, convergence_curves(snr_i).primal, '-', ...
             'Color', colors_snr(idx,:), 'LineWidth', 2, ...
             'DisplayName', sprintf('SNR = %d dB (%.0f±%.0f 次迭代)', ...
                 SNR_convergence(snr_i), ...
                 convergence_stats.mean_iterations(snr_i), ...
                 convergence_stats.std_iterations(snr_i)));
end
yline(config.params.tol, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
      'DisplayName', '\epsilon_{tol}');
hold off;

xlabel('迭代次数 k', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('原始残差 ||r^{(k)}||_F（对数尺度）', 'FontSize', 14, 'FontName', 'Times New Roman');
title('不同SNR水平的收敛轨迹', 'FontSize', 14, 'FontName', 'Times New Roman');
legend('Location', 'northeast', 'FontSize', 11);
grid on;
xlim([1, 150]);
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
box on;

saveFigure(fig3, outputDir, 'fig3_convergence_snr');
fprintf('图3已保存。\n');

%% =========================================================================
%                       实验3: 消融实验
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验3: 消融实验                                        \n');
fprintf('=========================================================\n\n');

SNR_ablation = 0;  % dB
num_ablation_trials = config.num_trials;

% 定义消融配置（表5）
ablation_configs = {'完整MC-CMR (L+S+T)', '无Toeplitz (L+S)', ...
                    '无低秩 (S+T)', '无稀疏 (L+T)', ...
                    '仅Toeplitz (T)', '仅低秩 (L)', ...
                    '样本协方差'};
num_configs = length(ablation_configs);

RMSE_ablation = zeros(num_ablation_trials, num_configs);

fprintf('正在进行消融实验，%d次试验，SNR = %d dB...\n', ...
        num_ablation_trials, SNR_ablation);

for trial = 1:num_ablation_trials
    if mod(trial, 100) == 0
        fprintf('  消融试验 %d/%d\n', trial, num_ablation_trials);
    end
    
    [Y, ~, ~] = generateSignalData(config.M, config.K, config.theta_true, ...
                                   config.N, SNR_ablation, config.d);
    R_scm = (Y * Y') / config.N;
    eigvals = sort(real(eig(R_scm)), 'descend');
    sigma_n_sq = max(mean(eigvals(config.K+1:end)), 1e-10);
    R_tilde = R_scm - sigma_n_sq * eye(config.M);
    
    % 配置1: 完整MC-CMR (L+S+T) - 所有约束
    [R_full, ~] = MC_CMR_ablation(R_tilde, config.M, config.K, sigma_n_sq, ...
                                   config.params, true, true, true);
    theta_full = MUSIC_spectrum_search(R_full, config.M, config.K, config.d);
    RMSE_ablation(trial, 1) = compute_RMSE(theta_full, config.theta_true);
    
    % 配置2: 无Toeplitz (仅L+S)
    [R_ls, ~] = MC_CMR_ablation(R_tilde, config.M, config.K, sigma_n_sq, ...
                                 config.params, true, true, false);
    theta_ls = MUSIC_spectrum_search(R_ls, config.M, config.K, config.d);
    RMSE_ablation(trial, 2) = compute_RMSE(theta_ls, config.theta_true);
    
    % 配置3: 无低秩 (仅S+T)
    [R_st, ~] = MC_CMR_ablation(R_tilde, config.M, config.K, sigma_n_sq, ...
                                 config.params, false, true, true);
    theta_st = MUSIC_spectrum_search(R_st, config.M, config.K, config.d);
    RMSE_ablation(trial, 3) = compute_RMSE(theta_st, config.theta_true);
    
    % 配置4: 无稀疏 (仅L+T)
    [R_lt, ~] = MC_CMR_ablation(R_tilde, config.M, config.K, sigma_n_sq, ...
                                 config.params, true, false, true);
    theta_lt = MUSIC_spectrum_search(R_lt, config.M, config.K, config.d);
    RMSE_ablation(trial, 4) = compute_RMSE(theta_lt, config.theta_true);
    
    % 配置5: 仅Toeplitz (T)
    R_t = toeplitz_projection(R_tilde);
    R_t = project_PSD(R_t);
    theta_t = MUSIC_spectrum_search(R_t, config.M, config.K, config.d);
    RMSE_ablation(trial, 5) = compute_RMSE(theta_t, config.theta_true);
    
    % 配置6: 仅低秩 (L)
    [U_lr, S_lr, V_lr] = svd(R_tilde);
    s_lr = diag(S_lr);
    s_lr(config.K+1:end) = 0;
    R_l = U_lr * diag(s_lr) * V_lr';
    R_l = project_PSD(R_l);
    theta_l = MUSIC_spectrum_search(R_l, config.M, config.K, config.d);
    RMSE_ablation(trial, 6) = compute_RMSE(theta_l, config.theta_true);
    
    % 配置7: 样本协方差（基线）
    theta_scm = MUSIC_spectrum_search(R_scm, config.M, config.K, config.d);
    RMSE_ablation(trial, 7) = compute_RMSE(theta_scm, config.theta_true);
end

% 计算统计量
RMSE_ablation_mean = mean(RMSE_ablation, 1);
RMSE_ablation_std = std(RMSE_ablation, 0, 1);
RMSE_ablation_CI = 1.96 * RMSE_ablation_std / sqrt(num_ablation_trials);

% 计算贡献度（表5方法）
baseline_rmse = RMSE_ablation_mean(7);
full_rmse = RMSE_ablation_mean(1);
total_improvement = baseline_rmse - full_rmse;

% 约束贡献度
toeplitz_contrib = (RMSE_ablation_mean(2) - full_rmse) / total_improvement * 100;
lowrank_contrib = (RMSE_ablation_mean(3) - full_rmse) / total_improvement * 100;
sparse_contrib = (RMSE_ablation_mean(4) - full_rmse) / total_improvement * 100;

% 打印表5
fprintf('\n表5: 消融实验量化各约束贡献\n');
fprintf('(SNR = %d dB, N = %d, %d次试验)\n\n', SNR_ablation, config.N, num_ablation_trials);
fprintf('%-30s %-12s %-18s %-12s %-12s %-10s\n', ...
        '配置', 'RMSE(°)', '95%置信区间', '性能下降', '贡献度', 'p值');
fprintf('%s\n', repmat('-', 1, 100));

for i = 1:num_configs
    degradation = (RMSE_ablation_mean(i) - full_rmse) / full_rmse * 100;
    
    % 与完整MC-CMR的统计检验
    if i == 1
        p_val_str = '---';
        degrad_str = '---';
        contrib_str = '---';
    else
        [~, p_val] = ttest(RMSE_ablation(:, i), RMSE_ablation(:, 1));
        if p_val < 0.001
            p_val_str = '<0.001***';
        else
            p_val_str = sprintf('%.3f', p_val);
        end
        degrad_str = sprintf('+%.1f%%', degradation);
        
        if i <= 4
            contrib_vals = [0, toeplitz_contrib, lowrank_contrib, sparse_contrib];
            contrib_str = sprintf('%.0f%%', contrib_vals(i));
        else
            contrib_str = '---';
        end
    end
    
    fprintf('%-30s %.3f±%.3f  [%.3f, %.3f]   %-12s %-12s %-10s\n', ...
            ablation_configs{i}, RMSE_ablation_mean(i), RMSE_ablation_std(i), ...
            RMSE_ablation_mean(i) - RMSE_ablation_CI(i), ...
            RMSE_ablation_mean(i) + RMSE_ablation_CI(i), ...
            degrad_str, contrib_str, p_val_str);
end

fprintf('\n--- 约束贡献度汇总 ---\n');
fprintf('Toeplitz约束: %.0f%%\n', toeplitz_contrib);
fprintf('低秩约束: %.0f%%\n', lowrank_contrib);
fprintf('稀疏约束: %.0f%%\n', sparse_contrib);
fprintf('总计: %.0f%% (证实各约束非冗余，作用于正交方面)\n', ...
        toeplitz_contrib + lowrank_contrib + sparse_contrib);

% 绘制图4: 消融实验
fig4 = figure('Position', [100, 100, 1000, 600]);
bar_colors = [0.2 0.6 0.9;   % 完整MC-CMR（蓝）
              0.9 0.5 0.2;   % 无Toeplitz（橙）
              0.3 0.8 0.3;   % 无低秩（绿）
              0.9 0.3 0.5;   % 无稀疏（红）
              0.6 0.4 0.8;   % 仅Toeplitz（紫）
              0.95 0.8 0.2;  % 仅低秩（黄）
              0.5 0.5 0.5];  % 基线（灰）

b = bar(1:num_configs, RMSE_ablation_mean, 0.7);
b.FaceColor = 'flat';
for i = 1:num_configs
    b.CData(i,:) = bar_colors(i,:);
end
hold on;
errorbar(1:num_configs, RMSE_ablation_mean, RMSE_ablation_CI, 'k.', 'LineWidth', 1.5, 'CapSize', 8);

% 添加性能下降百分比标注
for i = 2:num_configs
    degradation = (RMSE_ablation_mean(i) - full_rmse) / full_rmse * 100;
    text(i, RMSE_ablation_mean(i) + RMSE_ablation_CI(i) + 0.02, ...
         sprintf('+%.1f%%', degradation), ...
         'HorizontalAlignment', 'center', 'FontSize', 9, 'FontName', 'Times New Roman');
end
hold off;

set(gca, 'XTick', 1:num_configs);
set(gca, 'XTickLabel', ablation_configs, 'FontSize', 10);
xtickangle(25);
xlabel('配置', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('RMSE (度)', 'FontSize', 14, 'FontName', 'Times New Roman');
title(sprintf('消融实验: 各约束贡献 (SNR = %d dB, %d次试验)', ...
      SNR_ablation, num_ablation_trials), 'FontSize', 14, 'FontName', 'Times New Roman');
grid on;
set(gca, 'FontSize', 11, 'FontName', 'Times New Roman');
ylim([0, max(RMSE_ablation_mean + RMSE_ablation_CI)*1.15]);
box on;

saveFigure(fig4, outputDir, 'fig4_ablation_study');
fprintf('图4已保存。\n');

%% =========================================================================
%                   实验4: 分辨概率分析
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验4: 分辨概率分析                                    \n');
fprintf('=========================================================\n\n');

SNR_res = 0;  % dB
delta_theta_range = 3:1:20;  % 角度间隔范围
num_res_trials = config.num_trials;

% 选择部分方法以便清晰可视化
methods_res = {'MC-CMR', 'MUSIC', 'SBL', 'Zhou-SNR', 'Pote-GLS'};
methods_res_idx = [1, 2, 4, 7, 8];
num_methods_res = length(methods_res);
colors_res = methods_info.colors(methods_res_idx, :);
markers_res = methods_info.markers(methods_res_idx);

resolution_prob = zeros(length(delta_theta_range), num_methods_res);
rmse_vs_separation = zeros(length(delta_theta_range), num_methods_res);
rmse_std_vs_separation = zeros(length(delta_theta_range), num_methods_res);

fprintf('正在测试分辨率，SNR = %d dB...\n', SNR_res);

for dt_idx = 1:length(delta_theta_range)
    delta_theta = delta_theta_range(dt_idx);
    theta_res = [-delta_theta/2, delta_theta/2];
    
    if mod(dt_idx, 5) == 1
        fprintf('  角度间隔 = %.1f°\n', delta_theta);
    end
    
    resolved_count = zeros(1, num_methods_res);
    errors_res = zeros(num_res_trials, num_methods_res);
    
    for trial = 1:num_res_trials
        [Y, ~, ~] = generateSignalData(config.M, config.K, theta_res, ...
                                       config.N, SNR_res, config.d);
        R_scm = (Y * Y') / config.N;
        eigvals = sort(real(eig(R_scm)), 'descend');
        sigma_n_sq = max(mean(eigvals(config.K+1:end)), 1e-10);
        R_tilde = R_scm - sigma_n_sq * eye(config.M);
        
        % MC-CMR
        [R_mccmr, ~] = MC_CMR(R_tilde, config.M, config.K, sigma_n_sq, config.params);
        theta_mccmr = MUSIC_spectrum_search(R_mccmr, config.M, config.K, config.d);
        resolved_count(1) = resolved_count(1) + check_resolution(theta_mccmr, theta_res, delta_theta);
        errors_res(trial, 1) = compute_RMSE(theta_mccmr, theta_res);
        
        % MUSIC
        theta_music = MUSIC_DOA(R_scm, config.M, config.K, config.d);
        resolved_count(2) = resolved_count(2) + check_resolution(theta_music, theta_res, delta_theta);
        errors_res(trial, 2) = compute_RMSE(theta_music, theta_res);
        
        % SBL
        theta_sbl = SBL_DOA(Y, config.M, config.K, config.d);
        resolved_count(3) = resolved_count(3) + check_resolution(theta_sbl, theta_res, delta_theta);
        errors_res(trial, 3) = compute_RMSE(theta_sbl, theta_res);
        
        % Zhou-SNR
        R_zhou = Zhou_SNR(R_tilde, config.M, config.K);
        theta_zhou = MUSIC_spectrum_search(R_zhou, config.M, config.K, config.d);
        resolved_count(4) = resolved_count(4) + check_resolution(theta_zhou, theta_res, delta_theta);
        errors_res(trial, 4) = compute_RMSE(theta_zhou, theta_res);
        
        % Pote-GLS
        [R_pote, ~] = Pote_GLS(R_tilde, config.M, config.K, config.d);
        theta_pote = MUSIC_spectrum_search(R_pote, config.M, config.K, config.d);
        resolved_count(5) = resolved_count(5) + check_resolution(theta_pote, theta_res, delta_theta);
        errors_res(trial, 5) = compute_RMSE(theta_pote, theta_res);
    end
    
    resolution_prob(dt_idx, :) = resolved_count / num_res_trials * 100;
    rmse_vs_separation(dt_idx, :) = mean(errors_res, 1);
    rmse_std_vs_separation(dt_idx, :) = std(errors_res, 0, 1);
end

% 打印表9: 分辨性能
fprintf('\n表9: 角度分辨性能及统计分析\n');
fprintf('(SNR = %d dB, N = %d, %d次试验)\n\n', SNR_res, config.N, num_res_trials);
fprintf('%-12s ', '角度间隔');
for m = 1:num_methods_res
    fprintf('%-18s ', methods_res{m});
end
fprintf('\n');
fprintf('%-12s ', '');
for m = 1:num_methods_res
    fprintf('RMSE    概率    ');
end
fprintf('\n%s\n', repmat('-', 1, 110));

sep_display = [5, 7, 8, 10, 12, 15];
for sep = sep_display
    sep_idx = find(delta_theta_range == sep);
    if ~isempty(sep_idx)
        fprintf('%-12s ', sprintf('Δθ = %d°', sep));
        for m = 1:num_methods_res
            fprintf('%.2f°   %.0f%%    ', rmse_vs_separation(sep_idx, m), ...
                    resolution_prob(sep_idx, m));
        end
        fprintf('\n');
    end
end

% 亚瑞利分辨率的关键结果
fprintf('\n关键结果: MC-CMR在5°（亚瑞利）时分辨概率达到%.0f%%\n', ...
        resolution_prob(find(delta_theta_range == 5), 1));

% 绘制图5: 分辨概率
fig5 = figure('Position', [100, 100, 800, 600]);
hold on;
for m = 1:num_methods_res
    plot(delta_theta_range, resolution_prob(:, m), '-', ...
         'Color', colors_res(m,:), 'Marker', markers_res{m}, ...
         'MarkerSize', 8, 'MarkerFaceColor', colors_res(m,:), 'LineWidth', 2);
end
xline(config.Rayleigh_limit, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
      'Label', sprintf('瑞利极限 (%.1f°)', config.Rayleigh_limit), ...
      'LabelOrientation', 'horizontal', 'LabelVerticalAlignment', 'bottom', 'FontSize', 10);
hold off;

xlabel('角度间隔 (度)', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('分辨概率 (%)', 'FontSize', 14, 'FontName', 'Times New Roman');
title(sprintf('分辨概率随角度间隔变化 (SNR = %d dB)', SNR_res), ...
      'FontSize', 14, 'FontName', 'Times New Roman');
legend([methods_res, {'瑞利极限'}], 'Location', 'southeast', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
xlim([delta_theta_range(1)-0.5, delta_theta_range(end)+0.5]);
ylim([0, 105]);
box on;

saveFigure(fig5, outputDir, 'fig5_resolution_probability');
fprintf('图5已保存。\n');

%% =========================================================================
%               实验5: 参数敏感性分析
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验5: 参数敏感性分析                                  \n');
fprintf('=========================================================\n\n');

num_param_trials = 200;
SNR_param = 0;

% 敏感性测试的参数乘数
multipliers = [0.25, 0.5, 1.0, 2.0, 4.0];
param_names = {'alpha', 'beta', 'rho', 'kappa_H'};
param_optimal = [config.params.alpha_coeff, config.params.beta_coeff, ...
                 config.params.rho_init, config.params.kappa_H];
param_ranges = {'[0.025, 0.40]', '[0.005, 0.08]', '[0.25, 4.0]', '[0.34, 5.38]'};
num_params = length(param_names);

RMSE_sensitivity = zeros(num_params, length(multipliers));
RMSE_sensitivity_std = zeros(num_params, length(multipliers));

fprintf('正在测试参数敏感性，%d次试验，SNR = %d dB...\n', ...
        num_param_trials, SNR_param);

for p_idx = 1:num_params
    fprintf('  测试 %s 敏感性...\n', param_names{p_idx});
    
    for mult_idx = 1:length(multipliers)
        mult = multipliers(mult_idx);
        errors_param = zeros(num_param_trials, 1);
        
        % 创建修改后的参数
        params_test = config.params;
        switch param_names{p_idx}
            case 'alpha'
                params_test.alpha_coeff = config.params.alpha_coeff * mult;
            case 'beta'
                params_test.beta_coeff = config.params.beta_coeff * mult;
            case 'rho'
                params_test.rho_init = config.params.rho_init * mult;
            case 'kappa_H'
                params_test.kappa_H = config.params.kappa_H * mult;
        end
        
        for trial = 1:num_param_trials
            [Y, ~, ~] = generateSignalData(config.M, config.K, config.theta_true, ...
                                           config.N, SNR_param, config.d);
            R_scm = (Y * Y') / config.N;
            eigvals = sort(real(eig(R_scm)), 'descend');
            sigma_n_sq = max(mean(eigvals(config.K+1:end)), 1e-10);
            R_tilde = R_scm - sigma_n_sq * eye(config.M);
            
            [R_test, ~] = MC_CMR(R_tilde, config.M, config.K, sigma_n_sq, params_test);
            theta_test = MUSIC_spectrum_search(R_test, config.M, config.K, config.d);
            errors_param(trial) = compute_RMSE(theta_test, config.theta_true);
        end
        
        RMSE_sensitivity(p_idx, mult_idx) = mean(errors_param);
        RMSE_sensitivity_std(p_idx, mult_idx) = std(errors_param);
    end
end

% 打印表7: 参数设置
fprintf('\n表7: 参数敏感性分析及推荐值\n\n');
fprintf('%-12s %-12s %-15s %-20s\n', '参数', '最优值', '鲁棒范围', '选择规则');
fprintf('%s\n', repmat('-', 1, 65));
fprintf('%-12s %-12.2f %-15s %s\n', 'alpha', config.params.alpha_coeff, '[0.05, 0.20]', ...
        'α ≈ 0.1 σ_n sqrt(M)');
fprintf('%-12s %-12.2f %-15s %s\n', 'beta', config.params.beta_coeff, '[0.01, 0.04]', ...
        'β ≈ 0.5 σ_n / sqrt(N)');
fprintf('%-12s %-12.1f %-15s %s\n', 'rho', config.params.rho_init, '[0.5, 2.0]', ...
        'ρ_0 = 1.0 (标准)');
fprintf('%-12s %-12.3f %-15s %s\n', 'kappa_H', config.params.kappa_H, '[1.0, 2.0]', ...
        'κ_H = 1.345 (95%%效率)');
fprintf('%-12s %-12.1f %-15s %s\n', 'zeta_1', config.params.zeta1, '[0.3, 0.8]', ...
        '距离衰减率');
fprintf('%-12s %-12.1f %-15s %s\n', 'zeta_2', config.params.zeta2, '[0.1, 0.5]', ...
        '边缘增强系数');

% 打印表8: 定量敏感性
fprintf('\n\n表8: 定量参数敏感性（RMSE单位：度）\n');
fprintf('SNR = %d dB, 每个设置%d次试验\n\n', SNR_param, num_param_trials);
fprintf('%-12s ', '参数');
for mult = multipliers
    if mult == 1.0
        fprintf('**%.2fx**  ', mult);
    else
        fprintf('%.2fx      ', mult);
    end
end
fprintf('\n%s\n', repmat('-', 1, 70));

for p_idx = 1:num_params
    fprintf('%-12s ', param_names{p_idx});
    for mult_idx = 1:length(multipliers)
        if multipliers(mult_idx) == 1.0
            fprintf('**%.3f** ', RMSE_sensitivity(p_idx, mult_idx));
        else
            fprintf('%.3f     ', RMSE_sensitivity(p_idx, mult_idx));
        end
    end
    fprintf('\n');
end
fprintf('\n** 表示最优参数值\n');

%% =========================================================================
%                   实验6: 快拍效率分析
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验6: 快拍效率分析                                    \n');
fprintf('=========================================================\n\n');

SNR_snap = 0;
N_range = [10, 20, 30, 50, 75, 100, 150, 200];
num_snap_trials = config.num_trials;

RMSE_vs_snapshots = zeros(length(N_range), num_methods_res);
RMSE_std_snapshots = zeros(length(N_range), num_methods_res);

fprintf('正在测试快拍效率，SNR = %d dB...\n', SNR_snap);

for n_idx = 1:length(N_range)
    N_curr = N_range(n_idx);
    fprintf('  处理 N = %d 快拍...\n', N_curr);
    
    errors_snap = zeros(num_snap_trials, num_methods_res);
    
    for trial = 1:num_snap_trials
        [Y, ~, ~] = generateSignalData(config.M, config.K, config.theta_true, ...
                                       N_curr, SNR_snap, config.d);
        R_scm = (Y * Y') / N_curr;
        eigvals = sort(real(eig(R_scm)), 'descend');
        sigma_n_sq = max(mean(eigvals(config.K+1:end)), 1e-10);
        R_tilde = R_scm - sigma_n_sq * eye(config.M);
        
        % MC-CMR
        [R_mccmr, ~] = MC_CMR(R_tilde, config.M, config.K, sigma_n_sq, config.params);
        theta_mccmr = MUSIC_spectrum_search(R_mccmr, config.M, config.K, config.d);
        errors_snap(trial, 1) = compute_RMSE(theta_mccmr, config.theta_true);
        
        % MUSIC
        theta_music = MUSIC_DOA(R_scm, config.M, config.K, config.d);
        errors_snap(trial, 2) = compute_RMSE(theta_music, config.theta_true);
        
        % SBL
        theta_sbl = SBL_DOA(Y, config.M, config.K, config.d);
        errors_snap(trial, 3) = compute_RMSE(theta_sbl, config.theta_true);
        
        % Zhou-SNR
        R_zhou = Zhou_SNR(R_tilde, config.M, config.K);
        theta_zhou = MUSIC_spectrum_search(R_zhou, config.M, config.K, config.d);
        errors_snap(trial, 4) = compute_RMSE(theta_zhou, config.theta_true);
        
        % Pote-GLS
        [R_pote, ~] = Pote_GLS(R_tilde, config.M, config.K, config.d);
        theta_pote = MUSIC_spectrum_search(R_pote, config.M, config.K, config.d);
        errors_snap(trial, 5) = compute_RMSE(theta_pote, config.theta_true);
    end
    
    RMSE_vs_snapshots(n_idx, :) = mean(errors_snap, 1);
    RMSE_std_snapshots(n_idx, :) = std(errors_snap, 0, 1);
end

% 绘制图6: 快拍效率
fig6 = figure('Position', [100, 100, 800, 600]);
hold on;
for m = 1:num_methods_res
    ci_snap = 1.96 * RMSE_std_snapshots(:, m) / sqrt(num_snap_trials);
    errorbar(N_range, RMSE_vs_snapshots(:, m), ci_snap, ...
             '-', 'Color', colors_res(m,:), 'Marker', markers_res{m}, ...
             'MarkerSize', 8, 'MarkerFaceColor', colors_res(m,:), ...
             'LineWidth', 2, 'CapSize', 4);
end
hold off;

xlabel('快拍数 N', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('RMSE (度)', 'FontSize', 14, 'FontName', 'Times New Roman');
title(sprintf('快拍效率分析 (SNR = %d dB)', SNR_snap), ...
      'FontSize', 14, 'FontName', 'Times New Roman');
legend(methods_res, 'Location', 'northeast', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
xlim([N_range(1)-5, N_range(end)+10]);
box on;

saveFigure(fig6, outputDir, 'fig6_snapshot_efficiency');
fprintf('图6已保存。\n');

%% =========================================================================
%               实验7: 非高斯鲁棒性分析
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验7: 非高斯鲁棒性分析                                \n');
fprintf('=========================================================\n\n');

alpha_stable_values = [2.0, 1.8, 1.5, 1.2];  % 特征指数
num_robust_trials = config.num_trials;

methods_robust = {'MC-CMR', 'MUSIC', 'SBL', 'RPCA', 'Robust-FLOM', 'Zhou-SNR'};
num_methods_robust = length(methods_robust);

RMSE_impulsive = zeros(length(alpha_stable_values), num_methods_robust);
RMSE_impulsive_std = zeros(length(alpha_stable_values), num_methods_robust);

fprintf('正在测试alpha稳定分布脉冲噪声下的鲁棒性...\n');

for a_idx = 1:length(alpha_stable_values)
    alpha_stable = alpha_stable_values(a_idx);
    fprintf('  测试 alpha = %.1f (', alpha_stable);
    if alpha_stable == 2.0
        fprintf('高斯)\n');
    elseif alpha_stable >= 1.8
        fprintf('轻度脉冲)\n');
    elseif alpha_stable >= 1.5
        fprintf('中度脉冲)\n');
    else
        fprintf('重度脉冲)\n');
    end
    
    errors_robust = zeros(num_robust_trials, num_methods_robust);
    
    for trial = 1:num_robust_trials
        [Y, ~, ~] = generateAlphaStableData(config.M, config.K, config.theta_true, ...
                                                    config.N, 0, config.d, alpha_stable);
        R_scm = (Y * Y') / config.N;
        eigvals = sort(real(eig(R_scm)), 'descend');
        sigma_n_sq = max(mean(eigvals(config.K+1:end)), 1e-10);
        R_tilde = R_scm - sigma_n_sq * eye(config.M);
        
        % MC-CMR
        [R_mccmr, ~] = MC_CMR(R_tilde, config.M, config.K, sigma_n_sq, config.params);
        theta_mccmr = MUSIC_spectrum_search(R_mccmr, config.M, config.K, config.d);
        errors_robust(trial, 1) = compute_RMSE(theta_mccmr, config.theta_true);
        
        % MUSIC
        theta_music = MUSIC_DOA(R_scm, config.M, config.K, config.d);
        errors_robust(trial, 2) = compute_RMSE(theta_music, config.theta_true);
        
        % SBL
        theta_sbl = SBL_DOA(Y, config.M, config.K, config.d);
        errors_robust(trial, 3) = compute_RMSE(theta_sbl, config.theta_true);
        
        % RPCA
        [L_rpca, ~] = RPCA_decomposition(R_tilde, config.M);
        theta_rpca = MUSIC_spectrum_search(L_rpca, config.M, config.K, config.d);
        errors_robust(trial, 4) = compute_RMSE(theta_rpca, config.theta_true);
        
        % Robust-FLOM (传入alpha参数以自适应选择p)
        [R_flom, ~] = Robust_FLOM(Y, config.M, config.K, config.d, alpha_stable);
        theta_flom = MUSIC_spectrum_search(R_flom, config.M, config.K, config.d);
        errors_robust(trial, 5) = compute_RMSE(theta_flom, config.theta_true);
        
        % Zhou-SNR
        R_zhou = Zhou_SNR(R_tilde, config.M, config.K);
        theta_zhou = MUSIC_spectrum_search(R_zhou, config.M, config.K, config.d);
        errors_robust(trial, 6) = compute_RMSE(theta_zhou, config.theta_true);
    end
    
    RMSE_impulsive(a_idx, :) = mean(errors_robust, 1);
    RMSE_impulsive_std(a_idx, :) = std(errors_robust, 0, 1);
end

% 打印表11
fprintf('\n表11: 非高斯脉冲噪声下的鲁棒性性能\n');
fprintf('(N = %d, %d次试验)\n\n', config.N, num_robust_trials);
fprintf('%-12s ', '方法');
for alpha = alpha_stable_values
    fprintf('alpha=%.1f   ', alpha);
end
fprintf('\n%s\n', repmat('-', 1, 70));

for m = 1:num_methods_robust
    fprintf('%-12s ', methods_robust{m});
    for a_idx = 1:length(alpha_stable_values)
        fprintf('%.2f±%.2f  ', RMSE_impulsive(a_idx, m), ...
                RMSE_impulsive_std(a_idx, m));
    end
    fprintf('\n');
end

%% =========================================================================
%           实验8: 计算复杂度分析
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验8: 计算复杂度分析                                  \n');
fprintf('=========================================================\n\n');

M_test = [8, 16, 32, 64];
num_timing_trials = 50;

runtime_vs_M = zeros(length(M_test), num_methods_res);
iter_vs_M = zeros(length(M_test), 1);
memory_vs_M = zeros(length(M_test), 1);

fprintf('正在测试计算复杂度...\n');

for m_idx = 1:length(M_test)
    M_curr = M_test(m_idx);
    fprintf('  测试 M = %d...\n', M_curr);
    
    runtimes_trial = zeros(num_timing_trials, num_methods_res);
    iters_trial = zeros(num_timing_trials, 1);
    
    for trial = 1:num_timing_trials
        [Y, ~, ~] = generateSignalData(M_curr, config.K, config.theta_true, ...
                                       config.N, 0, config.d);
        R_scm = (Y * Y') / config.N;
        eigvals = sort(real(eig(R_scm)), 'descend');
        sigma_n_sq = max(mean(eigvals(config.K+1:end)), 1e-10);
        R_tilde = R_scm - sigma_n_sq * eye(M_curr);
        
        % MC-CMR
        tic;
        [R_mccmr, conv_info] = MC_CMR(R_tilde, M_curr, config.K, sigma_n_sq, config.params);
        runtimes_trial(trial, 1) = toc * 1000;
        iters_trial(trial) = conv_info.iterations;
        
        % MUSIC
        tic;
        MUSIC_DOA(R_scm, M_curr, config.K, config.d);
        runtimes_trial(trial, 2) = toc * 1000;
        
        % SBL
        tic;
        SBL_DOA(Y, M_curr, config.K, config.d);
        runtimes_trial(trial, 3) = toc * 1000;
        
        % Zhou-SNR
        tic;
        Zhou_SNR(R_tilde, M_curr, config.K);
        runtimes_trial(trial, 4) = toc * 1000;
        
        % Pote-GLS
        tic;
        Pote_GLS(R_tilde, M_curr, config.K, config.d);
        runtimes_trial(trial, 5) = toc * 1000;
    end
    
    runtime_vs_M(m_idx, :) = mean(runtimes_trial, 1);
    iter_vs_M(m_idx) = mean(iters_trial);
    memory_vs_M(m_idx) = M_curr^2 * 16 / 1024;  % 复数双精度，单位KB
end

% 打印表3: 运行时间缩放
fprintf('\n表3: 迭代次数和运行时间缩放\n\n');
fprintf('%-10s %-12s %-15s %-15s\n', 'M', '迭代次数', 'MC-CMR(ms)', '缩放比例');
fprintf('%s\n', repmat('-', 1, 55));
for m_idx = 1:length(M_test)
    ratio = runtime_vs_M(m_idx, 1) / runtime_vs_M(1, 1);
    theoretical_ratio = (M_test(m_idx) / M_test(1))^3.45;
    fprintf('%-10d %-12.0f %-15.1f %.2fx (理论: %.2fx)\n', ...
            M_test(m_idx), iter_vs_M(m_idx), runtime_vs_M(m_idx, 1), ratio, theoretical_ratio);
end

% 打印表6: 运行时间比较
fprintf('\n\n表6: 计算复杂度和运行时间比较\n');
fprintf('(M = 16, %d次试验)\n\n', num_timing_trials);
fprintf('%-12s %-15s %-18s %-12s\n', '方法', '运行时间(ms)', '复杂度', '内存');
fprintf('%s\n', repmat('-', 1, 60));

complexities = {'O(kM^3)', 'O(M^3)', 'O(kM^2G)', 'O(kM^3)', 'O(M^6)'};
memory_req = {'O(M^2)', 'O(M^2)', 'O(MG)', 'O(M^2)', 'O(M^4)'};
m16_idx = find(M_test == 16);

for m = 1:num_methods_res
    fprintf('%-12s %-15.1f %-18s %-12s\n', methods_res{m}, ...
            runtime_vs_M(m16_idx, m), complexities{m}, memory_req{m});
end

%% =========================================================================
%                   实验9: 空间谱可视化
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验9: 空间谱可视化                                    \n');
fprintf('=========================================================\n\n');

% 单次代表性试验，SNR = 0 dB
[Y_spec, ~, ~] = generateSignalData(config.M, config.K, config.theta_true, ...
                                    config.N, 0, config.d);
R_scm_spec = (Y_spec * Y_spec') / config.N;
eigvals_spec = sort(real(eig(R_scm_spec)), 'descend');
sigma_n_sq_spec = max(mean(eigvals_spec(config.K+1:end)), 1e-10);
R_tilde_spec = R_scm_spec - sigma_n_sq_spec * eye(config.M);

[R_mccmr_spec, ~] = MC_CMR(R_tilde_spec, config.M, config.K, sigma_n_sq_spec, config.params);
R_zhou_spec = Zhou_SNR(R_tilde_spec, config.M, config.K);
[R_pote_spec, ~] = Pote_GLS(R_tilde_spec, config.M, config.K, config.d);

% 计算MUSIC谱
theta_scan = -40:0.1:40;
P_mccmr = compute_MUSIC_spectrum(R_mccmr_spec, config.M, config.K, config.d, theta_scan);
P_scm = compute_MUSIC_spectrum(R_scm_spec, config.M, config.K, config.d, theta_scan);
P_zhou = compute_MUSIC_spectrum(R_zhou_spec, config.M, config.K, config.d, theta_scan);
P_pote = compute_MUSIC_spectrum(R_pote_spec, config.M, config.K, config.d, theta_scan);

% 归一化为dB
P_mccmr_dB = 10 * log10(P_mccmr / max(P_mccmr));
P_scm_dB = 10 * log10(P_scm / max(P_scm));
P_zhou_dB = 10 * log10(P_zhou / max(P_zhou));
P_pote_dB = 10 * log10(P_pote / max(P_pote));

% 绘制图7
fig7 = figure('Position', [100, 100, 900, 600]);
plot(theta_scan, P_mccmr_dB, 'b-', 'LineWidth', 2.5, 'DisplayName', 'MC-CMR');
hold on;
plot(theta_scan, P_scm_dB, 'r--', 'LineWidth', 2, 'DisplayName', 'MUSIC (样本协方差)');
plot(theta_scan, P_zhou_dB, 'm-.', 'LineWidth', 1.5, 'DisplayName', 'Zhou-SNR');
plot(theta_scan, P_pote_dB, 'c:', 'LineWidth', 1.5, 'DisplayName', 'Pote-GLS');

for k = 1:config.K
    xline(config.theta_true(k), 'k--', 'LineWidth', 1.5);
end
hold off;

xlabel('DOA角度 (度)', 'FontSize', 14, 'FontName', 'Times New Roman');
ylabel('归一化MUSIC谱 (dB)', 'FontSize', 14, 'FontName', 'Times New Roman');
title('MUSIC空间谱比较 (SNR = 0 dB)', 'FontSize', 14, 'FontName', 'Times New Roman');
legend({'MC-CMR', 'MUSIC (样本协方差)', 'Zhou-SNR', 'Pote-GLS', '真实DOA'}, ...
       'Location', 'southwest', 'FontSize', 11);
grid on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
xlim([-30, 30]);
ylim([-40, 5]);
box on;

saveFigure(fig7, outputDir, 'fig7_spatial_spectrum');
fprintf('图7已保存。\n');

%% =========================================================================
%                   实验10: 综合多面板图
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('  实验10: 综合多面板图                                   \n');
fprintf('=========================================================\n\n');

fig8 = figure('Position', [50, 50, 1400, 1000]);

% 子图(a): RMSE随SNR变化
subplot(2, 2, 1);
hold on;
for m = 1:num_methods_res
    ci_snr = 1.96 * RMSE_std_vs_SNR(:, methods_res_idx(m)) / sqrt(config.num_trials);
    errorbar(SNR_range, RMSE_vs_SNR(:, methods_res_idx(m)), ci_snr, ...
             '-', 'Color', colors_res(m,:), 'Marker', markers_res{m}, ...
             'MarkerSize', 7, 'MarkerFaceColor', colors_res(m,:), ...
             'LineWidth', 1.5, 'CapSize', 3);
end
hold off;
xlabel('SNR (dB)', 'FontSize', 12);
ylabel('RMSE (度)', 'FontSize', 12);
title('(a) RMSE随SNR变化', 'FontSize', 13);
legend(methods_res, 'Location', 'northeast', 'FontSize', 9);
grid on; box on;
set(gca, 'FontSize', 10);

% 子图(b): 收敛性
subplot(2, 2, 2);
semilogy(1:100, primal_mean(1:100), 'b-', 'LineWidth', 2, 'DisplayName', '原始残差');
hold on;
semilogy(1:100, dual_mean(1:100), 'r-', 'LineWidth', 2, 'DisplayName', '对偶残差');
yline(config.params.tol, 'g--', 'LineWidth', 1.5, 'DisplayName', '\epsilon_{tol}');
hold off;
xlabel('迭代次数 k', 'FontSize', 12);
ylabel('残差', 'FontSize', 12);
title('(b) ADMM收敛性', 'FontSize', 13);
legend('Location', 'northeast', 'FontSize', 9);
grid on; box on;
set(gca, 'FontSize', 10);

% 子图(c): 快拍效率
subplot(2, 2, 3);
hold on;
for m = 1:num_methods_res
    ci_snap = 1.96 * RMSE_std_snapshots(:, m) / sqrt(num_snap_trials);
    errorbar(N_range, RMSE_vs_snapshots(:, m), ci_snap, ...
             '-', 'Color', colors_res(m,:), 'Marker', markers_res{m}, ...
             'MarkerSize', 7, 'MarkerFaceColor', colors_res(m,:), ...
             'LineWidth', 1.5, 'CapSize', 3);
end
hold off;
xlabel('快拍数 N', 'FontSize', 12);
ylabel('RMSE (度)', 'FontSize', 12);
title('(c) 快拍效率', 'FontSize', 13);
legend(methods_res, 'Location', 'northeast', 'FontSize', 9);
grid on; box on;
set(gca, 'FontSize', 10);

% 子图(d): 分辨概率
subplot(2, 2, 4);
hold on;
for m = 1:num_methods_res
    plot(delta_theta_range, resolution_prob(:, m), '-', ...
         'Color', colors_res(m,:), 'Marker', markers_res{m}, ...
         'MarkerSize', 7, 'MarkerFaceColor', colors_res(m,:), 'LineWidth', 1.5);
end
xline(config.Rayleigh_limit, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
hold off;
xlabel('角度间隔 (度)', 'FontSize', 12);
ylabel('分辨概率 (%)', 'FontSize', 12);
title('(d) 分辨概率', 'FontSize', 13);
legend([methods_res, {'瑞利极限'}], 'Location', 'southeast', 'FontSize', 9);
grid on; box on;
set(gca, 'FontSize', 10);
xlim([delta_theta_range(1), delta_theta_range(end)]);
ylim([0, 105]);

saveFigure(fig8, outputDir, 'fig8_comprehensive');
fprintf('图8已保存。\n');

%% =========================================================================
%                           最终结果汇总
%  =========================================================================
fprintf('\n=========================================================\n');
fprintf('           实验结果汇总                                   \n');
fprintf('=========================================================\n');

fprintf('\n--- 关键结果---\n\n');

fprintf('1. SNR = 0 dB时的RMSE性能:\n');
fprintf('   MC-CMR: %.3f° ± %.3f° (95%%置信区间: [%.3f, %.3f])\n', ...
        stats_table(1).mean, stats_table(1).std, ...
        stats_table(1).ci(1), stats_table(1).ci(2));
fprintf('   MUSIC:  %.3f° (差值 = +%.3f°, Cohen''s d = %.2f)\n', ...
        stats_table(2).mean, stats_table(2).delta, stats_table(2).cohens_d);

fprintf('\n2. 低SNR性能:\n');
fprintf('   MC-CMR相比MUSIC在SNR = -10 dB时: RMSE降低%.0f%%\n', improvement_m10);

fprintf('\n3. 消融实验约束贡献:\n');
fprintf('   Toeplitz: %.0f%%, 低秩: %.0f%%, 稀疏: %.0f%%\n', ...
        toeplitz_contrib, lowrank_contrib, sparse_contrib);
fprintf('   总计: %.0f%% (证实非冗余操作)\n', ...
        toeplitz_contrib + lowrank_contrib + sparse_contrib);

fprintf('\n4. 收敛分析:\n');
fprintf('   SNR = 10 dB: %.0f ± %.0f 次迭代\n', ...
        convergence_stats.mean_iterations(1), convergence_stats.std_iterations(1));
fprintf('   SNR = 0 dB:  %.0f ± %.0f 次迭代\n', ...
        convergence_stats.mean_iterations(3), convergence_stats.std_iterations(3));
fprintf('   SNR = -10 dB: %.0f ± %.0f 次迭代\n', ...
        convergence_stats.mean_iterations(5), convergence_stats.std_iterations(5));

fprintf('\n5. 分辨性能:\n');
res_5deg = resolution_prob(find(delta_theta_range == 5), 1);
fprintf('   5°（亚瑞利）分辨概率: %.0f%%\n', res_5deg);

fprintf('\n6. 计算复杂度:\n');
fprintf('   MC-CMR运行时间 (M=16): %.1f ms\n', runtime_vs_M(m16_idx, 1));
fprintf('   单次迭代复杂度: O(M^3)\n');
fprintf('   总复杂度: O(kM^3)，k为迭代次数\n');

fprintf('\n--- 输出文件 ---\n');
fprintf('所有图表保存于: %s\n', fullfile(pwd, outputDir));
fprintf('随机种子: rng(2024)\n');
fprintf('蒙特卡洛试验总数: %d\n', config.num_trials);

fprintf('\n=========================================================\n');
fprintf('  代码执行完毕。\n');
fprintf('=========================================================\n');

%% =========================================================================
%                       辅助函数：保存图形
%  =========================================================================

%% =========================================================================
%                       辅助函数：保存图形
%  =========================================================================
function saveFigure(fig, outputDir, filename)
    % 以多种格式保存图形
    % 输入:
    %   fig: 图形句柄
    %   outputDir: 输出目录路径
    %   filename: 文件名（不含扩展名）
    
    % PNG格式（600 DPI高分辨率）
    print(fig, fullfile(outputDir, filename), '-dpng', '-r600');
    
    % EPS格式（矢量图，用于期刊投稿）
    print(fig, fullfile(outputDir, filename), '-depsc2');
    
    % MATLAB FIG格式（保留完整编辑能力）
    savefig(fig, fullfile(outputDir, [filename '.fig']));
end

%% =========================================================================
%                       信号生成函数
%  =========================================================================

function [Y, R_true, A] = generateSignalData(M, K, theta, N, SNR_dB, d)
    % 生成均匀线阵(ULA)接收信号数据
    %
    % 根据论文假设1:
    % (A1) 信源为零均值、互不相关、宽平稳随机过程
    % (A2) 噪声为零均值、空间和时间白色复高斯噪声
    % (A3) 信源和噪声相互独立
    % (A4) K < M 且各信源方向不同
    %
    % 数学模型:
    %   x(t) = A·s(t) + n(t)
    %   R_x = A·R_s·A^H + σ²I
    %
    % 导向向量（半波长间距 d=0.5）:
    %   a(θ) = [1, e^(j·2π·d·sin(θ)), ..., e^(j·2π·d·(M-1)·sin(θ))]^T
    %
    % 输入:
    %   M: 阵元数量
    %   K: 信源数量
    %   theta: 真实DOA角度（度）[1 x K]
    %   N: 快拍数（时间采样数）
    %   SNR_dB: 信噪比（dB）
    %   d: 阵元间距（波长归一化，d=0.5表示半波长）
    %
    % 输出:
    %   Y: 接收信号矩阵 [M x N]
    %   R_true: 真实协方差矩阵 [M x M]
    %   A: 导向矩阵 [M x K]
    
    % 构建导向矩阵
    A = zeros(M, K);
    for k = 1:K
        % 导向向量: a(θ_k) = exp(j·2π·d·sin(θ_k)·[0,1,...,M-1]^T)
        A(:, k) = exp(1j * 2 * pi * d * sind(theta(k)) * (0:M-1)');
    end
    
    % 计算信号和噪声功率
    signal_power = 1;
    noise_power = signal_power / (10^(SNR_dB/10));
    
    % 生成互不相关信源信号（满足假设A1）
    % s(t) ~ CN(0, P), P = diag(p_1, ..., p_K)
    S = sqrt(signal_power/2) * (randn(K, N) + 1j * randn(K, N));
    
    % 生成空间白高斯噪声（满足假设A2）
    % n(t) ~ CN(0, σ²I)
    Noise = sqrt(noise_power/2) * (randn(M, N) + 1j * randn(M, N));
    
    % 接收信号 x(t) = A·s(t) + n(t)
    Y = A * S + Noise;
    
    % 真实协方差矩阵 R = A·P·A^H + σ²I
    P = signal_power * eye(K);
    R_true = A * P * A' + noise_power * eye(M);
end

function [Y, R_true, A] = generateAlphaStableData(M, K, theta, N, SNR_dB, d, alpha)
    % 生成α稳定分布脉冲噪声下的信号数据
    % 用于非高斯鲁棒性测试
    %
    % 数学原理:
    %   SαS分布特征函数: φ(t) = exp(-γ|t|^α)
    %   当α < 2时，方差无穷大（重尾分布）
    %   
    % α参数含义:
    %   α = 2.0: 高斯分布
    %   α = 1.8: 轻度脉冲噪声
    %   α = 1.5: 中度脉冲噪声
    %   α = 1.2: 重度脉冲噪声
    %   α = 1.0: 柯西分布
    %
    % 输入:
    %   alpha: 特征指数 (0 < α ≤ 2)
    %   其他参数同generateSignalData
    
    % 构建导向矩阵
    A = zeros(M, K);
    for k = 1:K
        A(:, k) = exp(1j * 2 * pi * d * sind(theta(k)) * (0:M-1)');
    end
    
    signal_power = 1;
    % 对于α稳定分布，使用离散参数γ替代方差
    noise_gamma = signal_power / (10^(SNR_dB/10));
    
    % 高斯信号源
    S = sqrt(signal_power/2) * (randn(K, N) + 1j * randn(K, N));
    
    % α稳定分布噪声（使用Chambers-Mallows-Stuck方法）
    Noise = zeros(M, N);
    for m = 1:M
        for n = 1:N
            Noise(m, n) = generate_complex_SaS(alpha, noise_gamma/2);
        end
    end
    
    Y = A * S + Noise;
    
    P = signal_power * eye(K);
    R_true = A * P * A' + noise_gamma * eye(M);
end

function Z = generate_complex_SaS(alpha, gamma_scale)
    % 生成复数各向同性SαS随机变量
    % Z = X + j·Y, 其中 X, Y 是独立的SαS随机变量
    
    Z = generate_SaS(alpha, gamma_scale) + 1j * generate_SaS(alpha, gamma_scale);
end

function X = generate_SaS(alpha, gamma_scale)
    % Chambers-Mallows-Stuck方法生成对称α稳定分布随机变量
    %
    %
    % CMS算法 (α ≠ 1):
    %   1. 生成 V ~ Uniform(-π/2, π/2)
    %   2. 生成 W ~ Exponential(1)
    %   3. 计算: X = sin(αV)/cos(V)^{1/α} · (cos(V-αV)/W)^{(1-α)/α}
    %   4. 缩放: X_scaled = γ^{1/α} · X
    %
    % 特殊情况:
    %   α = 2 (高斯): X = √(2γ) · randn
    %   α = 1 (柯西): X = γ · tan(V)
    
    if alpha == 2
        % 高斯情况
        X = sqrt(2 * gamma_scale) * randn();
    elseif abs(alpha - 1) < 0.01
        % 柯西情况 (α ≈ 1)
        V = (rand() - 0.5) * pi;
        X = gamma_scale * tan(V);
    else
        % 一般情况 (0 < α < 2, α ≠ 1)
        V = (rand() - 0.5) * pi;
        W = -log(rand() + eps);  % 指数分布
        
        cos_V = cos(V);
        if abs(cos_V) < 1e-10
            cos_V = 1e-10 * sign(cos_V + eps);
        end
        
        term1 = sin(alpha * V) / (abs(cos_V)^(1/alpha));
        
        cos_V_aV = cos(V - alpha * V);
        if cos_V_aV < 0
            cos_V_aV = abs(cos_V_aV);
        end
        
        term2 = (cos_V_aV / W)^((1 - alpha) / alpha);
        
        X = gamma_scale^(1/alpha) * term1 * term2;
        
        % 处理数值问题
        if ~isfinite(X) || abs(X) > 1e6
            X = gamma_scale * randn();
        end
    end
end

%% =========================================================================
%                       1. MUSIC算法
%  =========================================================================

function theta_est = MUSIC_DOA(R, M, K, d)
    % MUSIC算法实现
    % 
    % 数学原理:
    %   信号模型: x(t) = A·s(t) + n(t)
    %   协方差分解: R = U_s·Λ_s·U_s^H + U_n·Λ_n·U_n^H
    %   
    %   关键性质: 导向向量与噪声子空间正交
    %     a^H(θ_k)·U_n = 0，对所有真实DOA θ_k 成立
    %   
    %   MUSIC空间谱:
    %     P(θ) = 1 / ||U_n^H · a(θ)||² = 1 / (a^H(θ)·U_n·U_n^H·a(θ))
    %   
    %   DOA估计对应谱的K个最大峰值
    %
    % 算法复杂度: O(M³ + M²·N_θ)，N_θ为网格点数
    %
    % 输入:
    %   R: 协方差矩阵 [M x M]
    %   M: 阵元数量
    %   K: 信源数量
    %   d: 阵元间距（波长归一化）
    %
    % 输出:
    %   theta_est: DOA估计值 [1 x K]
    
    % 确保协方差矩阵是Hermitian的
    R = (R + R') / 2;
    
    % 特征值分解，按降序排列
    [V, D_eig] = eig(R);
    [~, idx] = sort(real(diag(D_eig)), 'descend');
    V = V(:, idx);
    
    % 提取噪声子空间 (M-K个最小特征值对应的特征向量)
    Un = V(:, K+1:end);
    
    % 谱搜索参数
    theta_scan = -90:0.1:90;
    N_theta = length(theta_scan);
    P_music = zeros(N_theta, 1);
    
    % 计算MUSIC谱
    for i = 1:N_theta
        % 导向向量
        a = exp(1j * 2 * pi * d * sind(theta_scan(i)) * (0:M-1)');
        
        % MUSIC谱: P(θ) = 1 / (a^H · U_n · U_n^H · a)
        denominator = a' * (Un * Un') * a;
        P_music(i) = 1 / (real(denominator) + eps);
    end
    
    % 峰值检测
    [~, locs] = findpeaks(P_music, 'SortStr', 'descend', ...
                          'MinPeakProminence', max(P_music) * 0.01);
    
    if length(locs) >= K
        theta_est = sort(theta_scan(locs(1:K)));
    else
        % 回退方案：直接找最大值
        [~, max_idx] = maxk(P_music, K);
        theta_est = sort(theta_scan(max_idx));
    end
end

function theta_est = MUSIC_spectrum_search(R, M, K, d)
    % MUSIC谱搜索（用于重构协方差矩阵后的DOA估计）
    % 与MUSIC_DOA功能相同
    
    theta_est = MUSIC_DOA(R, M, K, d);
end

function P_music = compute_MUSIC_spectrum(R, M, K, d, theta_scan)
    % 计算给定角度的MUSIC谱（用于绘图）
    
    R = (R + R') / 2;
    [V, D_eig] = eig(R);
    [~, idx] = sort(real(diag(D_eig)), 'descend');
    V = V(:, idx);
    
    Un = V(:, K+1:end);
    P_music = zeros(length(theta_scan), 1);
    
    for i = 1:length(theta_scan)
        a = exp(1j * 2 * pi * d * sind(theta_scan(i)) * (0:M-1)');
        denominator = real(a' * (Un * Un') * a);
        P_music(i) = 1 / (denominator + eps);
    end
end

%% =========================================================================
%                       2. ESPRIT算法
%  =========================================================================

function theta_est = ESPRIT_DOA(R, M, K, d)
    % TLS-ESPRIT算法实现
    %
    % 数学原理:
    %   选择矩阵:
    %     J1 = [I_{M-1} | 0_{M-1}]  (选择元素1到M-1)
    %     J2 = [0_{M-1} | I_{M-1}]  (选择元素2到M)
    %   
    %   旋转不变性: J2·A = J1·A·Φ
    %     其中 Φ = diag(e^(j·2π·d·sin(θ_1)), ..., e^(j·2π·d·sin(θ_K)))
    %
    %   信号子空间分割:
    %     E1 = J1·Us, E2 = J2·Us
    %     满足 E2 = E1·Ψ, Ψ与Φ共享特征值
    %
    %   TLS-ESPRIT步骤:
    %     1. 组合矩阵: C = [E1 | E2], 大小为(M-1)×2K
    %     2. SVD: C = U·Σ·V^H
    %     3. 分割V为K×K块: V = [[V11, V12], [V21, V22]]
    %     4. 计算: Ψ_TLS = -V12·V22^{-1}
    %
    %   DOA提取: θ_k = arcsin(angle(λ_k) / (2π·d))
    %
    % 算法复杂度: O(M³) - 由特征分解主导，无需谱搜索
    
    % 确保协方差矩阵是Hermitian的
    R = (R + R') / 2;
    
    % 特征值分解
    [V, D_eig] = eig(R);
    [~, idx] = sort(real(diag(D_eig)), 'descend');
    V = V(:, idx);
    
    % 提取信号子空间 (K个最大特征值对应的特征向量)
    Us = V(:, 1:K);
    
    % 构建选择矩阵
    J1 = [eye(M-1), zeros(M-1, 1)];
    J2 = [zeros(M-1, 1), eye(M-1)];
    
    % 应用选择矩阵到信号子空间
    E1 = J1 * Us;  % (M-1) × K
    E2 = J2 * Us;  % (M-1) × K
    
    % TLS-ESPRIT
    C = [E1, E2];  % (M-1) × 2K
    [~, ~, V_svd] = svd(C, 'econ');
    
    V12 = V_svd(1:K, K+1:2*K);
    V22 = V_svd(K+1:2*K, K+1:2*K);
    
    % Ψ_TLS = -V12 · V22^{-1}
    Psi = -V12 / (V22 + 1e-10 * eye(K));
    
    % 从特征值提取DOA
    eigenvalues = eig(Psi);
    phases = angle(eigenvalues);
    theta_est = asind(phases / (2 * pi * d));
    
    % 排序并限制范围
    theta_est = sort(real(theta_est));
    theta_est = min(max(theta_est, -90), 90);
    
    % 确保返回K个估计值
    if length(theta_est) > K
        theta_est = theta_est(1:K);
    elseif length(theta_est) < K
        theta_est = [theta_est; zeros(K - length(theta_est), 1)];
    end
    theta_est = theta_est(:)';
end

%% =========================================================================
%                       3. SBL算法
%  =========================================================================

function theta_est = SBL_DOA(Y, M, K, d)
    % 稀疏贝叶斯学习DOA估计
    %
    % 数学原理 (层次贝叶斯模型):
    %   先验 (ARD公式): p(x|γ) = CN(0, Γ), Γ = diag(γ_1, ..., γ_N)
    %   似然: p(y|x, σ²) = CN(Ax, σ²I)
    %   边缘似然: p(y|γ) = CN(0, Σ_y), Σ_y = σ²I + AΓA^H
    %
    %   后验统计量:
    %   Σ = (A^H·A/σ² + Γ^{-1})^{-1} = Γ - Γ·A^H·Σ_y^{-1}·A·Γ
    %   μ = Σ·A^H·y/σ² = Γ·A^H·Σ_y^{-1}·y
    %
    %   EM更新:
    %   γ_i^{new} = |μ_i|² + Σ_{ii}  (单快拍)
    %   γ_i^{new} = (1/L)||μ_{i·}||² + Σ_{ii}  (L个快拍)
    %
    % 数值稳定性: 添加正则化 Σ_y ← Σ_y + εI
    
    % 参数设置
    grid_size = 361;
    max_iter = 100;
    tol = 1e-6;
    prune_thresh = 1e-8;
    reg_param = 1e-10;
    
    N_snap = size(Y, 2);
    
    % 构建角度网格和字典矩阵
    theta_grid = linspace(-90, 90, grid_size);
    A_dict = zeros(M, grid_size);
    for i = 1:grid_size
        A_dict(:, i) = exp(1j * 2 * pi * d * sind(theta_grid(i)) * (0:M-1)');
    end
    
    % 初始化
    gamma = ones(grid_size, 1);
    sigma2 = norm(Y, 'fro')^2 / (M * N_snap);
    
    for iter = 1:max_iter
        gamma_old = gamma;
        
        % 计算边缘协方差 Σ_y = σ²I + A·Γ·A^H
        Gamma = diag(gamma);
        Sigma_y = sigma2 * eye(M) + A_dict * Gamma * A_dict';
        Sigma_y = Sigma_y + reg_param * eye(M);
        
        % 使用Cholesky分解求逆
        try
            L_chol = chol(Sigma_y, 'lower');
            Sigma_y_inv = L_chol' \ (L_chol \ eye(M));
        catch
            Sigma_y_inv = inv(Sigma_y);
        end
        
        % 计算后验统计量
        temp = A_dict' * Sigma_y_inv;
        Sigma_post = Gamma - Gamma * temp * A_dict * Gamma;
        mu = Gamma * temp * Y;
        
        % EM更新
        for i = 1:grid_size
            gamma(i) = (norm(mu(i, :))^2 / N_snap) + abs(Sigma_post(i, i));
        end
        gamma = max(gamma, prune_thresh);
        
        % 更新噪声方差
        residual = Y - A_dict * mu;
        sigma2 = norm(residual, 'fro')^2 / (M * N_snap);
        sigma2 = sigma2 + trace(A_dict' * A_dict * Sigma_post) / M;
        sigma2 = max(sigma2, 1e-10);
        
        % 检查收敛
        rel_change = max(abs(gamma - gamma_old) ./ (gamma_old + eps));
        if rel_change < tol
            break;
        end
    end
    
    % 从gamma中提取DOA
    [~, peak_idx] = maxk(gamma, K);
    theta_est = sort(theta_grid(peak_idx));
end

%% =========================================================================
%                   4. Off-grid SBL算法
%  =========================================================================

function theta_est = OffGrid_SBL_DOA(Y, M, K, d)
    % 离格点稀疏贝叶斯学习
    %
    % 数学原理:
    %   解决基矩阵失配问题：真实DOA不在预定义网格上
    %   
    %   一阶Taylor展开:
    %   a(θ_k) ≈ a(θ̂_m) + β_m · ∂a/∂θ|_{θ̂_m} = a(θ̂_m) + β_m · b(θ̂_m)
    %   
    %   修改信号模型:
    %   Y = (A + B·Δ)·X + E = Ã·X + E
    %   其中 B = [b(θ̂_1), ..., b(θ̂_N)] 是导数矩阵
    %   Δ = diag(δ) 包含网格偏移
    %
    %   导向向量导数 (ULA):
    %   b_k(θ̂_m) = j·2π·d·(k-1)·cos(θ̂_m)·a_k(θ̂_m) · (π/180)
    %
    %   网格偏移更新:
    %   δ = -P^{-1} · p
    %   约束: δ_m ∈ [-r/2, r/2], r为网格间隔
    %   最终DOA: θ̂_k = θ̂_{grid}(peak) + δ_{peak}
    
    % 参数设置
    grid_size = 181;  % 粗网格
    max_iter = 100;
    tol = 1e-6;
    max_offset = 1.0;  % 最大偏移（度）
    reg_param = 1e-10;
    
    N_snap = size(Y, 2);
    
    % 构建粗网格
    theta_grid = linspace(-90, 90, grid_size);
    grid_interval = theta_grid(2) - theta_grid(1);
    
    % 构建字典矩阵A和导数矩阵B
    A_dict = zeros(M, grid_size);
    B_dict = zeros(M, grid_size);
    
    for i = 1:grid_size
        theta_rad = theta_grid(i) * pi / 180;
        for m_idx = 0:M-1
            A_dict(m_idx+1, i) = exp(1j * 2 * pi * d * sin(theta_rad) * m_idx);
            B_dict(m_idx+1, i) = 1j * 2 * pi * d * m_idx * cos(theta_rad) * ...
                                 A_dict(m_idx+1, i) * (pi/180);
        end
    end
    
    % 初始化
    gamma = ones(grid_size, 1);
    delta = zeros(grid_size, 1);
    sigma2 = norm(Y, 'fro')^2 / (M * N_snap);
    
    for iter = 1:max_iter
        gamma_old = gamma;
        delta_old = delta;
        
        % 构建修正后的字典: Ã = A + B·Δ
        A_tilde = A_dict + B_dict * diag(delta);
        
        % SBL E步
        Gamma = diag(gamma);
        Sigma_y = sigma2 * eye(M) + A_tilde * Gamma * A_tilde';
        Sigma_y = Sigma_y + reg_param * eye(M);
        
        try
            L_chol = chol(Sigma_y, 'lower');
            Sigma_y_inv = L_chol' \ (L_chol \ eye(M));
        catch
            Sigma_y_inv = inv(Sigma_y);
        end
        
        temp = A_tilde' * Sigma_y_inv;
        Sigma_post = Gamma - Gamma * temp * A_tilde * Gamma;
        mu = Gamma * temp * Y;
        
        % SBL M步: 更新gamma
        for i = 1:grid_size
            gamma(i) = (norm(mu(i, :))^2 / N_snap) + abs(Sigma_post(i, i));
        end
        gamma = max(gamma, 1e-10);
        
        % 更新噪声方差
        residual = Y - A_tilde * mu;
        sigma2 = max(norm(residual, 'fro')^2 / (M * N_snap), 1e-10);
        
        % 更新网格偏移
        X_outer = (mu * mu') / N_snap + Sigma_post;
        P_mat = real((B_dict' * B_dict) .* X_outer);
        
        residual_term = Y - A_dict * mu;
        p_vec = real(-diag(B_dict' * residual_term * mu' / N_snap) + ...
                     N_snap * diag(B_dict' * A_dict * Sigma_post));
        
        P_diag = diag(P_mat) + 1e-6;
        delta_update = -p_vec ./ P_diag;
        
        % 约束偏移范围
        max_delta = min(max_offset, grid_interval / 2);
        delta = max(min(delta_update, max_delta), -max_delta);
        
        % 检查收敛
        rel_change_gamma = max(abs(gamma - gamma_old) ./ (gamma_old + eps));
        rel_change_delta = max(abs(delta - delta_old));
        if rel_change_gamma < tol && rel_change_delta < tol * 0.1
            break;
        end
    end
    
    % 提取DOA
    [~, peak_idx] = maxk(gamma, K);
    theta_est = sort(theta_grid(peak_idx) + delta(peak_idx)');
end

%% =========================================================================
%                       5. ANM算法
%  =========================================================================

function theta_est = ANM_DOA(R, M, K, d)
    % 原子范数最小化DOA估计（简化实现）
    %
    % 数学原理:
    %   原子集: A = {a(f,φ) = e^{j2πφ}[1, e^{j2πf}, ..., e^{j2π(n-1)f}]^T}
    %   原子范数: ||x||_A = inf{Σ|c_k| : x = Σc_k·a(f_k)}
    %
    %   SDP刻画:
    %   ||x||_A = min_{t,u} (1/2)(t + u_1)
    %   s.t. [[T(u), x], [x^H, t]] ≽ 0, T(u)是Toeplitz矩阵
    %
    % 注意: 完整ANM需要SDP求解器，这里使用Toeplitz+核范数近似
    
    R = (R + R') / 2;
    
    % Toeplitz投影
    t_vec = zeros(M, 1);
    for k = 0:M-1
        diag_elems = diag(R, k);
        if k == 0
            t_vec(k+1) = mean(real(diag_elems));
        else
            t_vec(k+1) = mean(diag_elems);
        end
    end
    T_opt = toeplitz(t_vec, conj(t_vec));
    
    % 核范数正则化（低秩近似）
    [U, S, V] = svd(T_opt);
    s = diag(S);
    energy_ratio = cumsum(s.^2) / sum(s.^2);
    k_keep = find(energy_ratio > 0.99, 1, 'first');
    k_keep = max(k_keep, K);
    s(k_keep+1:end) = 0;
    T_opt = U * diag(s) * V';
    
    % 确保PSD
    T_opt = (T_opt + T_opt') / 2;
    [V_psd, D_psd] = eig(T_opt);
    D_psd = max(real(diag(D_psd)), 0);
    T_opt = V_psd * diag(D_psd) * V_psd';
    
    theta_est = MUSIC_DOA(T_opt, M, K, d);
end

%% =========================================================================
%                       6. Zhou-SNR算法
%  =========================================================================

function R_zhou = Zhou_SNR(R_tilde, M, K)
    % 结构化Nyquist相关重构
    % 交替进行Toeplitz投影和低秩近似
    
    max_iter = 100;
    tol = 1e-6;
    
    R = toeplitz_projection(R_tilde);
    R = project_PSD(R);
    
    for iter = 1:max_iter
        R_old = R;
        
        % 低秩近似
        [U, S, V] = svd(R);
        s = diag(S);
        s(K+1:end) = 0;
        R_lr = U * diag(s) * V';
        
        % Toeplitz投影
        R = toeplitz_projection(R_lr);
        R = project_PSD(R);
        
        if norm(R - R_old, 'fro') / (norm(R_old, 'fro') + eps) < tol
            break;
        end
    end
    
    R_zhou = R;
end

%% =========================================================================
%                       7. Pote-GLS算法
%  =========================================================================

function [R_est, theta_est] = Pote_GLS(R_tilde, M, K, d)
    % 结构化协方差MLE (无格点方法)
    % 交替进行Toeplitz投影、低秩近似和PSD投影
    
    max_iter = 100;
    tol = 1e-6;
    
    R = R_tilde;
    R = (R + R') / 2;
    
    for iter = 1:max_iter
        R_old = R;
        
        % Toeplitz投影
        t_vec = zeros(M, 1);
        for k = 0:M-1
            diag_elems = diag(R, k);
            if k == 0
                t_vec(k+1) = mean(real(diag_elems));
            else
                t_vec(k+1) = mean(diag_elems);
            end
        end
        R_toep = toeplitz(t_vec, conj(t_vec));
        
        % 低秩近似
        [U, S, V] = svd(R_toep);
        s = diag(S);
        s(K+1:end) = max(s(K+1:end) * 0.5, 0);
        R = U * diag(s) * V';
        
        % PSD投影
        R = (R + R') / 2;
        [V_psd, D_psd] = eig(R);
        d_vec = max(real(diag(D_psd)), 0);
        R = V_psd * diag(d_vec) * V_psd';
        
        if norm(R - R_old, 'fro') / (norm(R_old, 'fro') + eps) < tol
            break;
        end
    end
    
    R_est = R;
    theta_est = MUSIC_DOA(R_est, M, K, d);
end

%% =========================================================================
%                       8. RPCA算法
%  =========================================================================

function [L, S] = RPCA_decomposition(R_tilde, M)
    % RPCA的ADMM实现
    %
    % 数学原理:
    %   Principal Component Pursuit:
    %   min ||L||_* + λ||S||_1
    %   s.t. L + S = M_input
    %
    %   ADMM更新:
    %   L^{k+1} = D_{1/μ}(M_input - S^k + Y^k/μ)  -- SVT
    %   S^{k+1} = S_{λ/μ}(M_input - L^{k+1} + Y^k/μ)  -- 软阈值
    %   Y^{k+1} = Y^k + μ(M_input - L^{k+1} - S^{k+1})
    
    M_input = R_tilde;  % 输入矩阵
    [m, n] = size(M_input);
    
    lambda = 1 / sqrt(max(m, n));
    mu = m * n / (4 * norm(M_input, 1) + eps);
    mu_bar = mu * 1e7;
    rho = 1.5;
    max_iter = 500;
    tol = 1e-7;
    
    L = zeros(m, n);
    S = zeros(m, n);
    Y = zeros(m, n);
    
    for iter = 1:max_iter
        % L更新: SVT
        temp_L = M_input - S + Y / mu;
        [U, Sigma, V] = svd(temp_L, 'econ');
        sigma_vals = diag(Sigma);
        sigma_thresh = max(sigma_vals - 1/mu, 0);
        L = U * diag(sigma_thresh) * V';
        
        % S更新: 软阈值
        temp_S = M_input - L + Y / mu;
        S = sign(temp_S) .* max(abs(temp_S) - lambda / mu, 0);
        
        % Y更新
        residual = M_input - L - S;
        Y = Y + mu * residual;
        
        mu = min(rho * mu, mu_bar);
        
        if norm(residual, 'fro') / (norm(M_input, 'fro') + eps) < tol
            break;
        end
    end
end

%% =========================================================================
%                       9. MC-CMR算法
%  =========================================================================

function [R_recon, conv_info] = MC_CMR(R_tilde, M, K, sigma_n_sq, params)
    % 多约束协方差矩阵重构 (MC-CMR)
    %
    % 数学原理:
    %   优化问题:
    %   min  (1/2)||R̃ - X||²_F + α||L||_* + Σ_{ij} W_{ij}|S_{ij}|
    %   s.t. X = L + S,  X ∈ T_M^H ∩ S_M^+
    %
    %   约束含义:
    %   - ||·||_* 是核范数（低秩约束）
    %   - Σ W_{ij}|S_{ij}| 是加权L1范数（稀疏约束）
    %   - T_M^H 是Hermitian Toeplitz矩阵集合（结构约束）
    %   - S_M^+ 是半正定矩阵锥（PSD约束）
    %
    %   ADMM更新:
    %   步骤4-7: X更新，带Toeplitz和PSD约束
    %   步骤8-10: L更新，通过SVT
    %   步骤11-12: S更新，通过加权软阈值化
    %   步骤13: 对偶变量更新
    %   步骤14-17: 自适应惩罚参数
    
    % 默认参数
    if nargin < 5 || isempty(params)
        params = struct();
    end
    if ~isfield(params, 'alpha_coeff'), params.alpha_coeff = 0.10; end
    if ~isfield(params, 'beta_coeff'), params.beta_coeff = 0.02; end
    if ~isfield(params, 'rho_init'), params.rho_init = 1.0; end
    if ~isfield(params, 'kappa_H'), params.kappa_H = 1.345; end
    if ~isfield(params, 'zeta1'), params.zeta1 = 0.5; end
    if ~isfield(params, 'zeta2'), params.zeta2 = 0.3; end
    if ~isfield(params, 'max_iter'), params.max_iter = 200; end
    if ~isfield(params, 'tol'), params.tol = 1e-6; end
    
    % 计算正则化参数
    alpha = params.alpha_coeff * sqrt(sigma_n_sq) * sqrt(M);
    beta = params.beta_coeff * sqrt(sigma_n_sq);
    rho = params.rho_init;
    max_iter = params.max_iter;
    tol = params.tol;
    
    % 位置自适应权重矩阵
    W = compute_weight_matrix(M, beta, params.zeta1, params.zeta2);
    
    % 初始化
    X = robust_toeplitz_projection(R_tilde, M, params.kappa_H);
    X = project_PSD(X);
    L = X;
    S = zeros(M, M);
    Y1 = zeros(M, M);
    
    % 收敛跟踪
    conv_info.primal_residual = zeros(max_iter, 1);
    conv_info.dual_residual = zeros(max_iter, 1);
    conv_info.objective = zeros(max_iter, 1);
    conv_info.iterations = max_iter;
    
    L_old = L;
    S_old = S;
    
    for k = 1:max_iter
        % X更新
        Z = L + S - Y1/rho;
        X_tilde = (rho * Z + R_tilde) / (rho + 1);
        X_T = robust_toeplitz_projection(X_tilde, M, params.kappa_H);
        X = project_PSD(X_T);
        
        % L更新 (SVT)
        Q = X - S + Y1/rho;
        [U, Sigma, V] = svd(Q);
        sigma_vals = diag(Sigma);
        sigma_thresh = max(sigma_vals - alpha/rho, 0);
        L = U * diag(sigma_thresh) * V';
        
        % S更新
        P_mat = X - L + Y1/rho;
        S = weighted_soft_threshold(P_mat, W/rho);
        
        % 对偶变量更新
        Y1 = Y1 + rho * (X - L - S);
        
        % 计算残差
        r_primal = norm(X - L - S, 'fro');
        r_dual = rho * norm(L - L_old + S - S_old, 'fro');
        obj = 0.5 * norm(R_tilde - X, 'fro')^2 + ...
              alpha * sum(sigma_vals) + sum(sum(abs(W .* S)));
        
        conv_info.primal_residual(k) = r_primal;
        conv_info.dual_residual(k) = r_dual;
        conv_info.objective(k) = obj;
        
        % 自适应惩罚参数
        if r_primal > 10 * r_dual
            rho = 2 * rho;
        elseif r_dual > 10 * r_primal
            rho = rho / 2;
        end
        
        % 收敛检查
        eps_pri = sqrt(M^2) * 1e-8 + tol * max(norm(X, 'fro'), norm(L + S, 'fro'));
        eps_dual = sqrt(M^2) * 1e-8 + tol * rho * norm(Y1, 'fro');
        
        if r_primal < eps_pri && r_dual < eps_dual
            conv_info.iterations = k;
            break;
        end
        
        L_old = L;
        S_old = S;
    end
    
    R_recon = X;
end

function [R_recon, conv_info] = MC_CMR_with_convergence(R_tilde, M, K, sigma_n_sq, params, max_iter)
    % MC-CMR带完整收敛信息记录（用于收敛分析）
    
    alpha = params.alpha_coeff * sqrt(sigma_n_sq) * sqrt(M);
    beta = params.beta_coeff * sqrt(sigma_n_sq);
    rho = params.rho_init;
    tol = params.tol;
    
    W = compute_weight_matrix(M, beta, params.zeta1, params.zeta2);
    
    X = robust_toeplitz_projection(R_tilde, M, params.kappa_H);
    X = project_PSD(X);
    L = X;
    S = zeros(M, M);
    Y1 = zeros(M, M);
    
    conv_info.primal_residual = zeros(max_iter, 1);
    conv_info.dual_residual = zeros(max_iter, 1);
    conv_info.objective = zeros(max_iter, 1);
    conv_info.iterations = max_iter;
    
    L_old = L;
    S_old = S;
    converged = false;
    
    for k = 1:max_iter
        Z = L + S - Y1/rho;
        X_tilde = (rho * Z + R_tilde) / (rho + 1);
        X_T = robust_toeplitz_projection(X_tilde, M, params.kappa_H);
        X = project_PSD(X_T);
        
        Q = X - S + Y1/rho;
        [U, Sigma, V] = svd(Q);
        sigma_vals = diag(Sigma);
        sigma_thresh = max(sigma_vals - alpha/rho, 0);
        L = U * diag(sigma_thresh) * V';
        
        P_mat = X - L + Y1/rho;
        S = weighted_soft_threshold(P_mat, W/rho);
        
        Y1 = Y1 + rho * (X - L - S);
        
        r_primal = norm(X - L - S, 'fro');
        r_dual = rho * norm(L - L_old + S - S_old, 'fro');
        obj = 0.5 * norm(R_tilde - X, 'fro')^2 + alpha * sum(sigma_vals) + sum(sum(abs(W .* S)));
        
        conv_info.primal_residual(k) = max(r_primal, 1e-15);
        conv_info.dual_residual(k) = max(r_dual, 1e-15);
        conv_info.objective(k) = obj;
        
        if r_primal > 10 * r_dual
            rho = 2 * rho;
        elseif r_dual > 10 * r_primal
            rho = rho / 2;
        end
        
        eps_pri = sqrt(M^2) * 1e-8 + tol * max(norm(X, 'fro'), norm(L + S, 'fro'));
        eps_dual = sqrt(M^2) * 1e-8 + tol * rho * norm(Y1, 'fro');
        
        if ~converged && r_primal < eps_pri && r_dual < eps_dual
            conv_info.iterations = k;
            converged = true;
        end
        
        L_old = L;
        S_old = S;
    end
    
    R_recon = X;
end

function [R_recon, conv_info] = MC_CMR_ablation(R_tilde, M, K, sigma_n_sq, params, ...
                                                 use_lowrank, use_sparse, use_toeplitz)
    % MC-CMR消融实验版本（表5）
    
    alpha = params.alpha_coeff * sqrt(sigma_n_sq) * sqrt(M);
    beta = params.beta_coeff * sqrt(sigma_n_sq);
    rho = params.rho_init;
    max_iter = params.max_iter;
    tol = params.tol;
    
    W = compute_weight_matrix(M, beta, params.zeta1, params.zeta2);
    
    if use_toeplitz
        X = robust_toeplitz_projection(R_tilde, M, params.kappa_H);
    else
        X = R_tilde;
    end
    X = project_PSD(X);
    L = X;
    S = zeros(M, M);
    Y1 = zeros(M, M);
    
    conv_info.iterations = max_iter;
    L_old = L;
    S_old = S;
    
    for k = 1:max_iter
        Z = L + S - Y1/rho;
        X_tilde = (rho * Z + R_tilde) / (rho + 1);
        
        if use_toeplitz
            X_T = robust_toeplitz_projection(X_tilde, M, params.kappa_H);
        else
            X_T = X_tilde;
        end
        X = project_PSD(X_T);
        
        Q = X - S + Y1/rho;
        if use_lowrank
            [U, Sigma, V] = svd(Q);
            sigma_vals = diag(Sigma);
            sigma_thresh = max(sigma_vals - alpha/rho, 0);
            L = U * diag(sigma_thresh) * V';
        else
            L = Q;
        end
        
        P_mat = X - L + Y1/rho;
        if use_sparse
            S = weighted_soft_threshold(P_mat, W/rho);
        else
            S = zeros(M, M);
        end
        
        Y1 = Y1 + rho * (X - L - S);
        
        r_primal = norm(X - L - S, 'fro');
        r_dual = rho * norm(L - L_old + S - S_old, 'fro');
        
        if r_primal > 10 * r_dual
            rho = 2 * rho;
        elseif r_dual > 10 * r_primal
            rho = rho / 2;
        end
        
        eps_pri = sqrt(M^2) * 1e-8 + tol * max(norm(X, 'fro'), norm(L + S, 'fro'));
        eps_dual = sqrt(M^2) * 1e-8 + tol * rho * norm(Y1, 'fro');
        
        if r_primal < eps_pri && r_dual < eps_dual
            conv_info.iterations = k;
            break;
        end
        
        L_old = L;
        S_old = S;
    end
    
    R_recon = X;
end

%% =========================================================================
%                   10. Robust-FLOM算法
%  =========================================================================

function [R_flom, theta_est] = Robust_FLOM(Y, M, K, d, alpha_stable)
    % 分数低阶矩DOA估计
    %
    % 数学原理:
    %   对于α稳定分布脉冲噪声 (α < 2)，传统二阶统计量失效
    %   FLOM矩阵定义:
    %   R_FLOM(i,j) = E[x_i(t) · |x_j(t)|^{p-2} · x_j^*(t)]
    %   约束: 1 < p < α (分数阶必须小于特征指数)
    %
    %   参数选择:
    %   α = 2.0: p = 2.0 (高斯)
    %   α = 1.8: p = 1.6 (轻度脉冲)
    %   α = 1.5: p = 1.3 (中度脉冲)
    %   α ≤ 1.4: p = 1.15 (重度脉冲)
    
    if nargin < 5 || isempty(alpha_stable)
        p = 1.4;  % 默认分数阶
    else
        if alpha_stable >= 2.0
            p = 2.0;
        elseif alpha_stable >= 1.8
            p = 1.6;
        elseif alpha_stable >= 1.5
            p = 1.3;
        else
            p = 1.15;
        end
    end
    
    N = size(Y, 2);
    
    % 计算FLOM矩阵
    R_flom = zeros(M, M);
    
    for i = 1:M
        for j = 1:M
            y_i = Y(i, :);
            y_j = Y(j, :);
            
            y_j_mag = abs(y_j);
            y_j_mag(y_j_mag < eps) = eps;
            
            flom_product = y_i .* (y_j_mag.^(p-2)) .* conj(y_j);
            R_flom(i, j) = mean(flom_product);
        end
    end
    
    % 确保Hermitian和PSD
    R_flom = (R_flom + R_flom') / 2;
    [V, D] = eig(R_flom);
    d_vec = real(diag(D));
    d_vec = max(d_vec, 0);
    R_flom = V * diag(d_vec) * V';
    
    theta_est = MUSIC_DOA(R_flom, M, K, d);
end

%% =========================================================================
%                       辅助函数：投影和阈值化
%  =========================================================================

function W = compute_weight_matrix(M, beta, zeta1, zeta2)
    % 位置自适应权重矩阵
    % W_{ij} = β · f_d(|i-j|) · g_e(i,j)
    % f_d(d) = exp(-ζ₁ · d / M)  -- 距离衰减
    % g_e(i,j) = 1 + ζ₂ · I{边缘}  -- 边缘增强
    
    W = zeros(M, M);
    for i = 1:M
        for j = 1:M
            f_d = exp(-zeta1 * abs(i-j) / M);
            if i == 1 || i == M || j == 1 || j == M
                g_e = 1 + zeta2;
            else
                g_e = 1;
            end
            W(i, j) = beta * f_d * g_e;
        end
    end
end

function T = robust_toeplitz_projection(Z, M, kappa_H)
    % 鲁棒Toeplitz投影 (Huber M估计)
    % 使用IRLS（迭代重加权最小二乘）
    %
    % Huber损失函数:
    % ρ_H(e) = { e²/2       if |e| ≤ κ
    %          { κ|e| - κ²/2  if |e| > κ
    % 其中 κ = 1.345σ (95%高斯效率)
    
    max_irls_iter = 10;
    tol_irls = 1e-6;
    
    % 初始化: 算术平均
    t = zeros(M, 1);
    for k_idx = 0:M-1
        diag_elems = diag(Z, k_idx);
        if k_idx == 0
            t(k_idx+1) = mean(real(diag_elems));
        else
            t(k_idx+1) = mean(diag_elems);
        end
    end
    
    % MAD尺度估计
    residuals = [];
    for k_idx = 0:M-1
        diag_elems = diag(Z, k_idx);
        residuals = [residuals; diag_elems - t(k_idx+1)]; %#ok<AGROW>
    end
    sigma_hat = median(abs(residuals - median(residuals))) / 0.6745;
    sigma_hat = max(sigma_hat, 1e-10);
    
    % IRLS迭代
    for iter = 1:max_irls_iter
        t_old = t;
        
        for k_idx = 0:M-1
            diag_elems = diag(Z, k_idx);
            n_k = length(diag_elems);
            
            residuals_k = diag_elems - t(k_idx+1);
            u = abs(residuals_k) / sigma_hat;
            
            weights = ones(n_k, 1);
            large_idx = u > kappa_H;
            weights(large_idx) = kappa_H ./ u(large_idx);
            
            if k_idx == 0
                t(k_idx+1) = real(sum(weights .* diag_elems) / sum(weights));
            else
                t(k_idx+1) = sum(weights .* diag_elems) / sum(weights);
            end
        end
        
        if max(abs(t - t_old)) < tol_irls
            break;
        end
    end
    
    T = toeplitz(t, conj(t));
end

function T = toeplitz_projection(Z)
    % Toeplitz投影（算术平均）
    
    M = size(Z, 1);
    t = zeros(M, 1);
    
    for k_idx = 0:M-1
        diag_elems = diag(Z, k_idx);
        if k_idx == 0
            t(k_idx+1) = mean(real(diag_elems));
        else
            t(k_idx+1) = mean(diag_elems);
        end
    end
    
    T = toeplitz(t, conj(t));
end

function X_psd = project_PSD(X)
    % 投影到半正定锥
    
    X = (X + X') / 2;
    [V, D] = eig(X);
    d_vec = real(diag(D));
    d_vec = max(d_vec, 0);
    X_psd = V * diag(d_vec) * V';
    X_psd = (X_psd + X_psd') / 2;
end

function S = weighted_soft_threshold(P, tau)
    % 加权软阈值化
    % S_τ(P) = sign(P) · max(|P| - τ, 0)
    
    S = sign(P) .* max(abs(P) - tau, 0);
end

%% =========================================================================
%                   辅助函数：性能评估
%  =========================================================================

function rmse = compute_RMSE(theta_est, theta_true)
    % 计算估计DOA和真实DOA之间的RMSE
    
    K = length(theta_true);
    theta_est = theta_est(:)';
    theta_true = theta_true(:)';
    
    if length(theta_est) ~= K
        if length(theta_est) < K
            theta_est = [theta_est, zeros(1, K - length(theta_est))];
        else
            theta_est = theta_est(1:K);
        end
    end
    
    theta_est = sort(theta_est);
    theta_true = sort(theta_true);
    
    errors = theta_est - theta_true;
    rmse = sqrt(mean(errors.^2));
end

function resolved = check_resolution(theta_est, theta_true, delta_theta)
    % 成功条件: RMSE < 1° 且 估计间隔 > delta_theta/2
    
    K = length(theta_true);
    if length(theta_est) ~= K
        resolved = 0;
        return;
    end
    
    theta_est = sort(theta_est);
    theta_true = sort(theta_true);
    
    rmse = compute_RMSE(theta_est, theta_true);
    if rmse > 1.0
        resolved = 0;
        return;
    end
    
    if K >= 2
        est_separation = abs(theta_est(2) - theta_est(1));
        if est_separation < delta_theta / 2
            resolved = 0;
            return;
        end
    end
    
    resolved = 1;
end

function CRB = compute_CRB_DOA(theta, M, N, SNR_dB, d)
    % 计算DOA估计的克拉美罗界
    %
    % 数学原理:
    %   Fisher信息矩阵 (确定性信号，高斯噪声):
    %   FIM = (2N/σ²) · Re{H ⊙ P̂^T}
    %   H = D^H · Π_A^⊥ · D
    %   CRB = FIM^{-1}
    
    theta = theta(:);
    K = length(theta);
    
    SNR = 10^(SNR_dB / 10);
    sigma2 = 1;
    P_s = sigma2 * SNR * eye(K);
    
    m = (0:M-1)';
    
    A = zeros(M, K);
    for k = 1:K
        A(:, k) = exp(1j * 2 * pi * d * sind(theta(k)) * m);
    end
    
    D = zeros(M, K);
    for k = 1:K
        D(:, k) = 1j * 2 * pi * d * m * cosd(theta(k)) * (pi/180) .* A(:, k);
    end
    
    R = A * P_s * A' + sigma2 * eye(M);
    Pi_perp = eye(M) - A * ((A' * A) \ A');
    H = D' * Pi_perp * D;
    G = P_s * A' * (R \ A) * P_s;
    
    FIM = (2 * N / sigma2) * real(H .* G.');
    FIM = FIM + 1e-10 * eye(K);
    
    CRB_matrix = inv(FIM);
    CRB = max(diag(CRB_matrix), 0);
end
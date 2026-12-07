clc;
clear;
close all;

%% ===============================
% 1. 批处理参数
%% ===============================

% 需要比较的六个扩散系数
D_values = [0.22, 0.24, 0.26, 0.30, 0.35, 0.40];

% 景观输入文件夹依次为：
% landscapedata_New_final_0.2、..._0.22、..._0.4
landscape_root = 'E:\upgrate\ultimate\';

% 六组 D 共用的路径数据文件夹
dir_path = 'E:\upgrate\ultimate\New_path\';

% 每个 D 的结果分别保存到 D=0.2、D=0.22、...、D=0.4
output_root = 'E:\毕业论文\小论文\ai\figure2\补充\';

% 势能网格和路径相对景观表面的抬高量
mesh_offset = 0.2;
path_offset = 0.3;

% true：显示坐标刻度数字；false：隐藏坐标刻度数字
show_tick_labels = false;

%% ===============================
% 2. 复制 plot_landescape_noscale_all.m 的颜色与 Z 轴设置
%% ===============================

% 参考景观程序用以下七组 pot_U.csv 确定共同颜色范围。
% 注意：0.30 只参与颜色范围计算，不会额外生成 D=0.30 路径图。
color_reference_D_values = ...
    [0.20, 0.22, 0.24, 0.26, 0.30, 0.35, 0.40];
all_color_U_values = [];

for iD = 1:numel(color_reference_D_values)
    D_text = regexprep(sprintf('%.2f', ...
        color_reference_D_values(iD)), '0+$', '');
    landscape_dir = fullfile(landscape_root, ...
        ['landscapedata_New_final_', D_text]);
    pot_file = fullfile(landscape_dir, 'pot_U.csv');

    if ~isfile(pot_file)
        error('找不到参考颜色范围所需的 D=%s 文件：%s', ...
            D_text, pot_file);
    end

    U_temp = readmatrix(pot_file);
    U_temp = U_temp(isfinite(U_temp));
    all_color_U_values = ...
        [all_color_U_values; U_temp(:)]; %#ok<AGROW>
end

if isempty(all_color_U_values)
    error('参考 pot_U.csv 中没有可用于设置颜色范围的有限值。');
end

% 与 plot_landescape_noscale_all.m 完全相同的颜色范围算法。
% 此范围只控制颜色映射，不会修改或截断路径图的 U 数值。
common_lower = min(all_color_U_values);
common_upper = prctile(all_color_U_values, 99);
common_clim = [common_lower, common_upper];

% 与参考程序完全相同的 Z 轴范围和刻度
common_zlim = [0, 18.0];
common_zticks = [0, 6, 12, 18];

fprintf('统一颜色范围：[%.6g, %.6g]\n', ...
    common_clim(1), common_clim(2));
fprintf('统一 Z 轴范围：[%.6g, %.6g]\n', ...
    common_zlim(1), common_zlim(2));
fprintf('统一 Z 轴刻度：');
fprintf(' %.6g', common_zticks);
fprintf('\n');

%% ===============================
% 3. 路径分类（六组 D 共用）
%% ===============================

% 蓝色路径
paths_1 = { ...
    'club_to_goblet.csv', ...
    'club_to_ciliated.csv', ...
    'club_to_krt8.csv'};

% 绿色路径
paths_2 = { ...
    'at2_to_at1.csv', ...
    'at2_to_krt8.csv'};

% 橙色路径
paths_3 = {'krt8_to_at1.csv'};

%% ===============================
% 4. 逐个 D 绘制景观带路径图
%% ===============================

for iD = 1:numel(D_values)
    D = D_values(iD);
    D_text = regexprep(sprintf('%.2f', D), '0+$', '');

    landscape_dir = fullfile(landscape_root, ...
        ['landscapedata_New_final_', D_text]);
    out_dir = fullfile(output_root, ['D=', D_text]);

    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    fprintf('\n===== 正在绘制 D = %s =====\n', D_text);

    %% 4.1 读取当前 D 的势能景观
    Xgrid = readmatrix(fullfile(landscape_dir, 'Xgrid.csv'));
    Ygrid = readmatrix(fullfile(landscape_dir, 'Ygrid.csv'));
    U_raw = readmatrix(fullfile(landscape_dir, 'pot_U_raw.csv'));

    if ~isequal(size(Xgrid), size(Ygrid), size(U_raw))
        error(['D=%s 的 Xgrid、Ygrid 和 pot_U_raw 尺寸不一致：', ...
               'X=%s，Y=%s，U=%s'], ...
              D_text, mat2str(size(Xgrid)), mat2str(size(Ygrid)), ...
              mat2str(size(U_raw)));
    end

    %% 4.2 处理无效值（不截断任何有限势能值）
    U = U_raw;
    U(~isfinite(U)) = NaN;

    % 防止 surf、mesh 和路径插值出现破洞
    U = fillmissing(U, 'nearest', 1);
    U = fillmissing(U, 'nearest', 2);

    %% 4.3 绘制势能地形
    fig = figure('Color', 'w');

    surf(Xgrid, Ygrid, U, ...
        'EdgeColor', 'none', ...
        'FaceColor', 'interp', ...
        'FaceAlpha', 1);

    colormap(jet(256));
    caxis(common_clim);
    shading interp;
    lighting none;

    xlabel('UMAP1');
    ylabel('UMAP2');
    zlabel('Potential');

    x_lim = [-4.5, 15.0];
    y_lim = [0.4, 16.3];

    xlim(x_lim);
    ylim(y_lim);
    zlim(common_zlim);

    xticks([-4, 0, 4, 8, 12]);
    yticks([0, 4, 8, 12, 16]);
    zticks(common_zticks);

    set(gca, 'FontName', 'Arial', ...
        'FontSize', 16, ...
        'LineWidth', 1.5, ...
        'TickDir', 'out', ...
        'Color', 'white');

    if ~show_tick_labels
        set(gca, 'XTickLabel', [], ...
            'YTickLabel', [], ...
            'ZTickLabel', []);
    end

    pbaspect([1 1 0.8]);
    view([-156, 35]);
    box on;

    % 参考程序未手工指定颜色条刻度，保持 MATLAB 自动刻度
    colorbar;

    hold on;

    %% 4.4 绘制势能网格（黑色格线）
    mesh(Xgrid(1:8:end, 1:8:end), ...
         Ygrid(1:8:end, 1:8:end), ...
         U(1:8:end, 1:8:end) + mesh_offset, ...
         'EdgeColor', 'k', ...
         'LineWidth', 0.6, ...
         'FaceColor', 'none');

    %% 4.5 绘制蓝色路径
    for i = 1:length(paths_1)
        path_data = readmatrix(fullfile(dir_path, paths_1{i}));
        U_on = interpolateU(Xgrid, Ygrid, U, path_data);
        valid = isfinite(U_on);

        plot3(path_data(valid, 1), ...
              path_data(valid, 2), ...
              U_on(valid) + path_offset, ...
              'LineWidth', 3, ...
              'Color', [0.2 0.7 1.0]);
    end

    %% 4.6 绘制绿色路径
    for i = 1:length(paths_2)
        path_data = readmatrix(fullfile(dir_path, paths_2{i}));
        U_on = interpolateU(Xgrid, Ygrid, U, path_data);
        valid = isfinite(U_on);

        plot3(path_data(valid, 1), ...
              path_data(valid, 2), ...
              U_on(valid) + path_offset, ...
              'LineWidth', 3, ...
              'Color', [0.10 0.65 0.25]);
    end

    %% 4.7 绘制橙色路径
    for i = 1:length(paths_3)
        path_data = readmatrix(fullfile(dir_path, paths_3{i}));
        U_on = interpolateU(Xgrid, Ygrid, U, path_data);
        valid = isfinite(U_on);

        plot3(path_data(valid, 1), ...
              path_data(valid, 2), ...
              U_on(valid) + path_offset, ...
              'LineWidth', 3, ...
              'Color', [0.95 0.55 0.15]);
    end

    hold off;

    %% 4.8 保存当前 D 的结果
    saveas(fig, fullfile(out_dir, 'landscape_lap.fig'));
    print(fig, '-dpdf', '-r600', ...
        fullfile(out_dir, 'landscape_lap.pdf'));

    close(fig);
end


fprintf('\n六个 D 的景观带路径图已全部完成。\n');

%% ===============================
% 5. 插值函数（作者自定义）
%% ===============================

function U_path = interpolateU(Xgrid, Ygrid, U, path_data)
    U_path = interp2(Xgrid, Ygrid, U, ...
        path_data(:, 1), path_data(:, 2), 'linear');
end

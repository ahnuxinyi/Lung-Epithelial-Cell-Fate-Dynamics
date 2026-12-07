%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Landscape / Flux / Force Visualization
% Adapted for lung landscape data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc;
clear;
close all;

%% ===================== basic parameters =====================

dir = 'E:\upgrate\ultimate\landscapedata_New_final_0.3\';
out_dir = 'E:\毕业论文\小论文\ai\figure1\';

% 这里必须和 Python 里的 Tra_grid 一致
grid = 200;

% 这里必须和 Python 里的 D 一致
D = 0.3;

%% ===================== read data =====================

Xgrid = readmatrix([dir, 'Xgrid.csv']);
Ygrid = readmatrix([dir, 'Ygrid.csv']);
pot_U = readmatrix([dir, 'pot_U.csv']);
mean_Fx = readmatrix([dir, 'mean_Fx.csv']);
mean_Fy = readmatrix([dir, 'mean_Fy.csv']);
p_tra = readmatrix([dir, 'p_tra.csv']);

%% ===================== transpose to match meshgrid =====================

%U = pot_U';
U = pot_U;
P = p_tra';
mean_Fx = mean_Fx';
mean_Fy = mean_Fy';

%% ===================== check data =====================

fprintf('Xgrid size: %d x %d\n', size(Xgrid,1), size(Xgrid,2));
fprintf('Ygrid size: %d x %d\n', size(Ygrid,1), size(Ygrid,2));
fprintf('U size: %d x %d\n', size(U,1), size(U,2));

fprintf('U NaN number: %d\n', sum(isnan(U(:))));
fprintf('U Inf number: %d\n', sum(isinf(U(:))));
fprintf('U min: %.4f\n', min(U(:), [], 'omitnan'));
fprintf('U max: %.4f\n', max(U(:), [], 'omitnan'));

size(Xgrid)
size(Ygrid)
size(pot_U)
size(U)

%% ===================== process U for visualization =====================

% 把 Inf 先改成 NaN
U(~isfinite(U)) = NaN;

% 用 99% 分位数截断极端高势能
upper = prctile(U(:), 99);
U(U > upper) = upper;

% 补缺失值，防止 surf 出现破洞
U = fillmissing(U, 'nearest', 1);
U = fillmissing(U, 'nearest', 2);

% 可选：轻微平滑，只用于画图展示
% 如果不想平滑，可以注释掉这一行
U_plot = imgaussfilt(U, 1.0);

% P 和 mean_Fx / mean_Fy 也要处理 NaN
P(~isfinite(P)) = 0;
mean_Fx(~isfinite(mean_Fx)) = 0;
mean_Fy(~isfinite(mean_Fy)) = 0;

%% ===================== common axis setting =====================

x_range = [-4.5, 15.0];
y_range = [0.4, 16.0];

x_tick_values = [-4, 0, 4, 8, 12];
y_tick_values = [0, 4, 8, 12, 16];

%% ===================== figure 1: 3D landscape =====================

l = figure(1);

surf(Xgrid, Ygrid, U_plot, ...
    'LineStyle', 'none', ...
    'FaceColor', 'interp', ...
    'FaceAlpha', 1);

colormap(jet(256));
shading interp;
lighting gouraud;
camlight headlight;

xlabel('UMAP1');
ylabel('UMAP2');
zlabel('Potential');

xlim(x_range);
ylim(y_range);
xticks(x_tick_values);
yticks(y_tick_values);

set(gca, 'FontName', 'Arial');
set(gca, 'FontSize', 18);
set(gca, 'LineWidth', 2);
set(gca, 'TickDir', 'out');
set(gca, 'Color', 'white');
set(gca, 'XColor', [0 0 0]);
set(gca, 'YColor', [0 0 0]);
set(gca, 'ZColor', [0 0 0]);

pbaspect([1 1 0.7]);
box on;
colorbar;

view([30, 45]);

hold on;

% 添加黑色网格线
mesh(Xgrid(1:8:end, 1:8:end), ...
     Ygrid(1:8:end, 1:8:end), ...
     U_plot(1:8:end, 1:8:end) + 0.2, ...
     'LineStyle', '-', ...
     'LineWidth', 0.5, ...
     'EdgeColor', 'k', ...
     'FaceColor', 'none');

hold off;

saveas(l, [out_dir, 'lung_landscape.fig']);
print(l, [out_dir, 'lung_landscape.tif'], '-r600', '-dtiff');
print(l, '-r600', '-dpdf', [out_dir, 'lung_landscape.pdf']);

%% ===================== prepare gradient =====================

dx = mean(diff(Xgrid(1, :)));
dy = mean(diff(Ygrid(:, 1)));

[GUx, GUy] = gradient(U_plot, dx, dy);
[GPx, GPy] = gradient(P, dx, dy);

% Fokker-Planck probability flux
Jx = mean_Fx .* P - D * GPx;
Jy = mean_Fy .* P - D * GPy;

mg = 1:12:grid;
ng = mg;

%% ===================== figure 2: flux =====================

f = figure(2);

pcolor(Xgrid, Ygrid, U_plot);
shading interp;
colormap(jet(256));

xlabel('UMAP1');
ylabel('UMAP2');

xlim(x_range);
ylim(y_range);
xticks(x_tick_values);
yticks(y_tick_values);

set(gca, 'FontName', 'Arial');
set(gca, 'FontSize', 18);
set(gca, 'LineWidth', 2);
set(gca, 'TickDir', 'out');
set(gca, 'Color', 'white');

pbaspect([1 1 1]);
box off;
colorbar;

hold on;

E = Jx.^2 + Jy.^2;
JJx = Jx ./ (sqrt(E) + eps);
JJy = Jy ./ (sqrt(E) + eps);

quiver(Xgrid(mg, ng), Ygrid(mg, ng), ...
       JJx(mg, ng), JJy(mg, ng), ...
       0.5, 'color', 'k', 'LineWidth', 1);

hold off;

saveas(f, [out_dir, 'lung_flux.fig']);
print(f, [out_dir, 'lung_flux.tif'], '-r600', '-dtiff');
print(f, '-r600', '-dpdf', [out_dir, 'lung_flux.pdf']);

%% ===================== figure 3: mean force =====================

m = figure(3);

pcolor(Xgrid, Ygrid, U_plot);
shading interp;
colormap(jet(256));

%xlabel('UMAP1');
%ylabel('UMAP2');
%xlim(x_range);
%ylim(y_range);
%xticks(x_tick_values);
%yticks(y_tick_values);
xlim(x_range);
ylim(y_range);
% 不显示横纵坐标刻度数字
xticks([]);
yticks([]);
% 不显示横纵坐标标签
xlabel('');
ylabel('');

set(gca, 'FontName', 'Arial');
set(gca, 'FontSize', 18);
set(gca, 'LineWidth', 2);
set(gca, 'TickDir', 'out');
set(gca, 'Color', 'white');

pbaspect([1 1 1]);
box off;
%colorbar;
cb = colorbar;
cb.Ticks = [];

hold on;

EE = mean_Fx.^2 + mean_Fy.^2;
FFx = mean_Fx ./ (sqrt(EE) + eps);
FFy = mean_Fy ./ (sqrt(EE) + eps);

quiver(Xgrid(mg, ng), Ygrid(mg, ng), ...
       FFx(mg, ng), FFy(mg, ng), ...
       0.5, 'color', 'k', 'LineWidth', 1);

hold off;

saveas(m, [out_dir, 'lung_mean_F.fig']);
print(m, [out_dir, 'lung_mean_F.tif'], '-r600', '-dtiff');
print(m, '-r600', '-dpdf', [out_dir, 'lung_mean_F.pdf']);

%% ===================== figure 4: gradient force =====================

g = figure(4);

pcolor(Xgrid, Ygrid, U_plot);
shading interp;
colormap(jet(256));

xlabel('UMAP1');
ylabel('UMAP2');

xlim(x_range);
ylim(y_range);
xticks(x_tick_values);
yticks(y_tick_values);

set(gca, 'FontName', 'Arial');
set(gca, 'FontSize', 18);
set(gca, 'LineWidth', 2);
set(gca, 'TickDir', 'out');
set(gca, 'Color', 'white');

pbaspect([1 1 1]);
box off;
colorbar;

hold on;

Fgradx = -D * GUx;
Fgrady = -D * GUy;

EEE = Fgradx.^2 + Fgrady.^2;
FFgradx = Fgradx ./ (sqrt(EEE) + eps);
FFgrady = Fgrady ./ (sqrt(EEE) + eps);

quiver(Xgrid(mg, ng), Ygrid(mg, ng), ...
       FFgradx(mg, ng), FFgrady(mg, ng), ...
       0.5, 'color', 'k', 'LineWidth', 1);

hold off;

saveas(g, [out_dir, 'lung_grad_F.fig']);
print(g, [out_dir, 'lung_grad_F.tif'], '-r600', '-dtiff');
print(g, '-r600', '-dpdf', [out_dir, 'lung_grad_F.pdf']);

%% ===================== figure 5: gradient force and rotational flux =====================

c = figure(5);

pcolor(Xgrid, Ygrid, U_plot);
shading interp;
colormap(jet(256));

%xlabel('UMAP1');
%ylabel('UMAP2');
%xlim(x_range);
%ylim(y_range);
%xticks(x_tick_values);
%yticks(y_tick_values);
xlim(x_range);
ylim(y_range);
% 不显示横纵坐标刻度数字
xticks([]);
yticks([]);
% 不显示横纵坐标标签
xlabel('');
ylabel('');

set(gca, 'FontName', 'Arial');
set(gca, 'FontSize', 18);
set(gca, 'LineWidth', 2);
set(gca, 'TickDir', 'out');
set(gca, 'Color', 'white');

pbaspect([1 1 1]);
box off;
%colorbar;
cb = colorbar;
cb.Ticks = [];

hold on;

% 梯度力：
% F_gradient = -D * grad(U)
Fgradx = -D * GUx;
Fgrady = -D * GUy;

EEE = Fgradx.^2 + Fgrady.^2;
FFgradx = Fgradx ./ (sqrt(EEE) + eps);
FFgrady = Fgrady ./ (sqrt(EEE) + eps);

% 旋度通量：
% mean force = gradient force + rotational flux
% 因此 rotational flux = mean force - gradient force
Fcurlx = mean_Fx - Fgradx;
Fcurly = mean_Fy - Fgrady;

EEEE = Fcurlx.^2 + Fcurly.^2;
FFcurlx = Fcurlx ./ (sqrt(EEEE) + eps);
FFcurly = Fcurly ./ (sqrt(EEEE) + eps);

mg_combined = 1:12:grid;
ng_combined = mg_combined;

% 白色梯度力箭头
quiver(Xgrid(mg_combined, ng_combined), ...
       Ygrid(mg_combined, ng_combined), ...
       FFgradx(mg_combined, ng_combined), ...
       FFgrady(mg_combined, ng_combined), ...
       0.5, 'color', 'w', 'LineWidth', 1.4);

% 黑色旋度通量箭头
quiver(Xgrid(mg_combined, ng_combined), ...
       Ygrid(mg_combined, ng_combined), ...
       FFcurlx(mg_combined, ng_combined), ...
       FFcurly(mg_combined, ng_combined), ...
       0.5, 'color', 'k', 'LineWidth', 1.0);
hold off;

saveas(c, [out_dir, 'lung_grad_force_rotational_flux.fig']);
print(c, [out_dir, 'lung_grad_force_rotational_flux.tif'], '-r600', '-dtiff');
print(c, '-r600', '-dpdf', [out_dir, 'lung_grad_force_rotational_flux.pdf']);


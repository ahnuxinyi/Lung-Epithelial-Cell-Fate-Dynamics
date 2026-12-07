clc;
clear;
close all;

%% ===============================
% 2. 路径：mouse retina
%% ===============================
landscape_dir = 'E:\upgrate\ultimate\landscapedata_New_final_0.3\';
dir_path = 'E:\upgrate\ultimate\New_path\';
out_dir = 'E:\毕业论文\小论文\ai\figure1\';

%% ===============================
% 2. 读取势能景观
%% ===============================
Xgrid = readmatrix(fullfile(landscape_dir,'Xgrid.csv'));
Ygrid = readmatrix(fullfile(landscape_dir,'Ygrid.csv'));
%U     = readmatrix(fullfile(landscape_dir,'pot_U.csv'))';
U     = readmatrix(fullfile(landscape_dir,'pot_U.csv'));
% ⚠️ 转置非常关键

%% ===============================
% 3. 绘制势能地形
%% ===============================
figure('Color','w');
surf(Xgrid, Ygrid, U, 'EdgeColor','none');
alpha(0.9);
colormap(jet);
shading interp;
lighting none;          % ✅ 关掉光照，颜色才真实
alpha(1);

xlabel('UMAP1');
ylabel('UMAP2');
zlabel('Potential');

set(gca,'FontName','Arial','FontSize',16,'LineWidth',2);
set(gca,'TickDir','out','Color','white');
pbaspect([1 0.9 0.8]);

x_lim = [-4.5, 15.0];
y_lim = [0.4, 16.3];
z_lim = [0, 15];

xticks([-4, 0, 4, 8, 12]);
yticks([0, 4, 8, 12, 16]);
zticks([0, 5, 10, 15]);

view([-156, 49]);
pbaspect([1 1 0.8]);

box on;
hold on;

% =========隐藏XYZ三轴刻度短线+刻度数值=========
%带刻度标
%set(gca, 'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', [],'LineWidth',1.5);
%不带刻度标
%set(gca,...
%    'XTick',[],...
%    'YTick',[],...
%    'ZTick',[],...
%    'LineWidth',1.5); % 这里直接设置坐标轴边框粗细，按需改数值（2是当前值，调大可加粗）
% axis off

%% ===============================
% 4. 势能网格（黑色格线）
%% ===============================
mesh(Xgrid(1:8:end,1:8:end), ...
     Ygrid(1:8:end,1:8:end), ...
     U(1:8:end,1:8:end)+0.2, ...
     'EdgeColor','k','LineWidth',0.6,'FaceColor','none');

%% ===============================
% 5. 路径分类
%% ===============================

% 🔵 
paths_1 = { ...
    'club_to_goblet.csv','club_to_ciliated.csv','club_to_krt8.csv'};

% 🟢 
paths_2 = { ...
    'at2_to_at1.csv','at2_to_krt8.csv'};

% 🟠 
paths_3 = { ...
    'krt8_to_at1.csv'};

%% ===============================
% 6. 绘制路径
%% ===============================

% 1
for i = 1:length(paths_1)
    path = readmatrix(fullfile(dir_path,paths_1{i}));
    U_on = interpolateU(Xgrid,Ygrid,U,path);
    valid = ~isnan(U_on);

    plot3(path(valid,1), ...
          path(valid,2), ...
          U_on(valid)+0.3, ...
          'LineWidth',3,'Color',[0.2 0.7 1.0]);
end

% 2
for i = 1:length(paths_2)
    path = readmatrix(fullfile(dir_path,paths_2{i}));
    U_on = interpolateU(Xgrid,Ygrid,U,path);
    valid = ~isnan(U_on);

    plot3(path(valid,1), ...
          path(valid,2), ...
          U_on(valid)+0.3, ...
          'LineWidth',3,'Color',[0.10 0.65 0.25]);
end

% 3
for i = 1:length(paths_3)
    path = readmatrix(fullfile(dir_path,paths_3{i}));
    U_on = interpolateU(Xgrid,Ygrid,U,path);
    valid = ~isnan(U_on);

    plot3(path(valid,1), ...
          path(valid,2), ...
          U_on(valid)+0.3, ...
          'LineWidth',3,'Color',[0.95 0.55 0.15]);
end

%% ===============================
% 7. 保存
%% ===============================
saveas(gcf, fullfile(out_dir,'landscape_lap.fig'));
print(gcf,'-dpdf','-r600', fullfile(out_dir,'3d景观图.pdf'));

%% ===============================
% 8. 插值函数（作者自定义）
%% ===============================
function U_path = interpolateU(Xgrid,Ygrid,U,path)
    U_path = interp2(Xgrid,Ygrid,U, ...
                     path(:,1),path(:,2),'linear');
end

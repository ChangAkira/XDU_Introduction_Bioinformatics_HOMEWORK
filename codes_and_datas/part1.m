%% part1.m
% 
clear;
clc;
%% 读取csv
% 读取csv文件备用。csv文件名预先处理，去除最前面的.和最后面的(1)，在Excle里计算方差并筛选方差大的100个
data_cancercell=readcell('BreastTumor_CancerCell_GeneExpression.csv');
data_tcell=readcell('BreastTumor_TCell_GeneExpression.csv');
data_pure_cancercell=cell2mat(data_cancercell(2:end, 2:end-2));
data_pure_tcell=cell2mat(data_tcell(2:end, 2:end-2));
%% 1. 这一段准备cancercell的无向完全图数据
% 节点名称、节点数量
node_name_cancercell=data_cancercell(2:end,1);
node_count_cancercell=length(node_name_cancercell);
for temp_i=1:node_count_cancercell
    node_name_cancercell{temp_i}=[char(node_name_cancercell{temp_i}),'/CancerCell'];
end

%% 这一段画了cancercell的无向完全图
% 使用邻接矩阵
% 创建一个 N x N 的全 1 矩阵，将对角线设为 0
adjMatrix = ones(node_count_cancercell) - eye(node_count_cancercell);
G_cancercell_1 = graph(adjMatrix, node_name_cancercell);

disp('基于 cell 数组行构建的完全图:');
disp(G_cancercell_1);

% 可视化图
figure;
plot(G_cancercell_1,'NodeLabel', G_cancercell_1.Nodes.Name);
title('G_cancercell_1');

%% 接下来做tcell的无向完全图，复制上面的过程

%% 这一段准备tcell的无向完全图数据
% 节点名称、节点数量
node_name_tcell=data_tcell(2:end,1);
node_count_tcell=length(node_name_tcell);
for temp_i=1:node_count_tcell
    node_name_tcell{temp_i}=[char(node_name_tcell{temp_i}),'/TCell'];
end

%% 这一段画了tcell的无向完全图
% 使用邻接矩阵
% 创建一个 N x N 的全 1 矩阵，将对角线设为 0
adjMatrix = ones(node_count_tcell) - eye(node_count_tcell);
G_tcell_1 = graph(adjMatrix, node_name_tcell);

disp('基于 cell 数组行构建的完全图:');
disp(G_tcell_1);

% 可视化图
figure;
plot(G_tcell_1,'NodeLabel', G_tcell_1.Nodes.Name);
title('G_tcell_1');

%% 2. 读取配体-受体相互作用数据
data_LR = readtable('LigandReceptor_Human.txt', 'Delimiter', '\t', 'ReadVariableNames', false);
data_LR.Properties.VariableNames = {'LigandGene', 'ReceptorGene'};  %表头
ligandGenes_name_list = data_LR.LigandGene;
receptorGenes_name_list = data_LR.ReceptorGene;

node_name_combined = unique([node_name_cancercell'; node_name_tcell']);

%% 准备内部连接边
% G.Edges 是一个表，G.Edges.EndNodes 包含源节点和目标节点的名称
edges_name_intra_sourcenode = [G_cancercell_1.Edges.EndNodes(:,1); G_tcell_1.Edges.EndNodes(:,1)];
edges_name_intra_targetnode = [G_cancercell_1.Edges.EndNodes(:,2); G_tcell_1.Edges.EndNodes(:,2)];


%% 准备细胞间连接边
edges_name_inter_sourcenode = {}; % 初始化源节点列表
edges_name_inter_targetnode = {}; % 初始化目标节点列表

count_interactions = size(data_LR, 1);
for temp_i = 1:count_interactions
    node_name_ligand_gene = ligandGenes_name_list{temp_i};
    node_name_receptor_gene = receptorGenes_name_list{temp_i};

    % 构造完整的节点名称，包括细胞类型后缀
    % 例如：'ICOSLG/CancerCell', 'ICOS/TCell'
    node_name_ligand_cancercell = [char(node_name_ligand_gene), '/CancerCell']; % 使用char()确保是字符数组拼接
    node_name_receptor_tcell = [char(node_name_receptor_gene), '/TCell'];
    node_name_ligand_tcell = [char(node_name_ligand_gene), '/TCell'];
    node_name_receptor_cancercell = [char(node_name_receptor_gene), '/CancerCell'];

    % 只有当配体或受体基因**确实存在于**我们筛选出的高变基因中时，才添加这条边，确保不会尝试连接不存在的节点。
    is_ligand_cancer_node_in_G1 = ismember(node_name_ligand_cancercell, node_name_cancercell);
    is_receptor_tcell_node_in_G2 = ismember(node_name_receptor_tcell, node_name_tcell);
    is_ligand_tcell_node_in_G2 = ismember(node_name_ligand_tcell, node_name_tcell);
    is_receptor_cancer_node_in_G1 = ismember(node_name_receptor_cancercell, node_name_cancercell);

    % 添加细胞间连接边 1：配体基因名/CancerCell —— 受体基因名/Tcell
    if is_ligand_cancer_node_in_G1 && is_receptor_tcell_node_in_G2
        edges_name_inter_sourcenode{end+1} = node_name_ligand_cancercell;
        edges_name_inter_targetnode{end+1} = node_name_receptor_tcell;
    end

    % 添加细胞间连接边 2：配体基因名/Tcell —— 受体基因名/CancerCell
    if is_ligand_tcell_node_in_G2 && is_receptor_cancer_node_in_G1
        edges_name_inter_sourcenode{end+1} = node_name_ligand_tcell;
        edges_name_inter_targetnode{end+1} = node_name_receptor_cancercell;
    end
end


%% 合并所有边并构建最终图
edges_final_source_nodes = [edges_name_intra_sourcenode; edges_name_inter_sourcenode'];
edges_final_target_nodes = [edges_name_intra_targetnode; edges_name_inter_targetnode'];
%edges_final_source_nodes = edges_name_inter_sourcenode';
%edges_final_target_nodes = edges_name_inter_targetnode';


%% 构建最终的组合图
count_nodes_combined = length(node_name_combined);

G_combined = graph(zeros(count_nodes_combined), node_name_combined);

%% 边的权重列表
% 前边的都是细胞内边，先计算这些

count_edges_intra = length(edges_name_intra_sourcenode); 
count_edges_inter = length(edges_name_inter_sourcenode); 

edges_weights_intra=zeros(count_edges_intra,1);

for temp_i=1:count_edges_intra

    [temp_name, ~, ~] = regexp(edges_name_intra_sourcenode{temp_i}, '(.*)/([A-Za-z]+Cell)', 'tokens', 'match');  %获取细胞类型
    temp_cell_type = temp_name{1}{2};
    if strcmp(temp_cell_type, 'CancerCell')
        [~,temp_gene_index_source]=ismember(edges_name_intra_sourcenode{temp_i},node_name_cancercell);  %获取索引
        [~,temp_gene_index_target]=ismember(edges_name_intra_targetnode{temp_i},node_name_cancercell);
        edges_weights_intra(temp_i)=abs(corr((data_pure_cancercell(temp_gene_index_source,:))', (data_pure_cancercell(temp_gene_index_target,:))', 'Type', 'Spearman'));
    elseif strcmp(temp_cell_type, 'TCell')
        [~,temp_gene_index_source]=ismember(edges_name_intra_sourcenode{temp_i},node_name_tcell);  %获取索引
        [~,temp_gene_index_target]=ismember(edges_name_intra_targetnode{temp_i},node_name_tcell);
        edges_weights_intra(temp_i)=abs(corr((data_pure_cancercell(temp_gene_index_source,:))', (data_pure_cancercell(temp_gene_index_target,:))', 'Type', 'Spearman'));%corr需要输入列向量，因此需要转置
    end
end
%到此计算了斯皮尔曼绝对值，接下来进行归一化和反相
temp_min=min(edges_weights_intra);
temp_max=max(edges_weights_intra);
edges_weights_intra=(edges_weights_intra-temp_min)/(temp_max-temp_min);
edges_weights_intra=1-edges_weights_intra;
%% 
% 然后算细胞之间的，从现在的temp_i开始，走count_edges_inter个数量，即999000~999027（肺为例）
edges_weights_inter=zeros(count_edges_inter,1);

for temp_i=count_edges_intra+1:count_edges_intra+count_edges_inter
    [temp_name_source, ~, ~] = regexp(edges_name_inter_sourcenode{temp_i-count_edges_intra}, '(.*)/([A-Za-z]+Cell)', 'tokens', 'match');  %获取细胞类型
    temp_cell_type_source = temp_name_source{1}{2};

    if strcmp(temp_cell_type_source, 'CancerCell')    %cancercell-->tcell
        [~,temp_gene_index_source]=ismember(edges_name_inter_sourcenode{temp_i-count_edges_intra},node_name_cancercell);  %获取索引
        [~,temp_gene_index_target]=ismember(edges_name_inter_targetnode{temp_i-count_edges_intra},node_name_tcell);
        edges_weights_inter(temp_i-count_edges_intra)=mean(data_pure_cancercell(temp_gene_index_source,:))*mean(data_pure_tcell(temp_gene_index_target,:));%均值的乘积
    elseif strcmp(temp_cell_type_source, 'TCell')    %tcell-->cancercell
        [~,temp_gene_index_source]=ismember(edges_name_inter_sourcenode{temp_i-count_edges_intra},node_name_tcell);  %获取索引
        [~,temp_gene_index_target]=ismember(edges_name_inter_targetnode{temp_i-count_edges_intra},node_name_cancercell);
        edges_weights_inter(temp_i-count_edges_intra)=mean(data_pure_tcell(temp_gene_index_source,:))*mean(data_pure_cancercell(temp_gene_index_target,:));
    end
end
%到此计算了均值的乘积，接下来进行归一化和反相
temp_min=min(edges_weights_inter);
temp_max=max(edges_weights_inter);
edges_weights_inter=(edges_weights_inter-temp_min)/(temp_max-temp_min);
edges_weights_inter=1-edges_weights_inter;

%%
edges_weights=[edges_weights_intra;edges_weights_inter];
%% 
% 将所有准备好的边和它们的权重（这里都是1）添加到这个图中。
G_combined = addedge(G_combined, edges_final_source_nodes, edges_final_target_nodes, edges_weights);

disp('最终的组合图 (包含内部完全图和细胞间连接):');
disp(G_combined);

%% 可视化
% 根据细胞类型给节点上色，增强可视化效果
node_colors_combined = zeros(count_nodes_combined, 3); % 初始化为默认颜色
for temp_i = 1:count_nodes_combined
    temp_nodeName = node_name_combined{temp_i};
    if contains(temp_nodeName, '/CancerCell')
        node_colors_combined(temp_i,:) = [1 0 0]; % 红色代表癌细胞节点
    elseif contains(temp_nodeName, '/TCell')
        node_colors_combined(temp_i,:) = [0 0 1]; % 蓝色代表 T 细胞节点
    else
        node_colors_combined(temp_i,:) = [0.5 0.5 0.5]; % 其他颜色
    end
end

figure;
h_plot_final = plot(G_combined, 'NodeColor', node_colors_combined,'EdgeColor', [0.5 0.5 0.5]);
title('癌细胞与 T 细胞的组合配体-受体相互作用图');

% 添加图例
hold on; % 保持当前图，以便添加新的绘图元素

% 创建一个虚拟的红色点用于癌细胞图例
h_cancer = scatter(NaN, NaN, [], [1 0 0], 'filled');
% NaN, NaN 表示点的位置不在图上，这样它就不会实际显示出来
% [] 表示默认大小
% [1 0 0] 是红色
% 'filled' 表示填充的散点

% 创建一个虚拟的蓝色点用于T细胞图例
h_tcell = scatter(NaN, NaN, [], [0 0 1], 'filled');
% [0 0 1] 是蓝色

% 添加图例，并指定图例项的句柄和文本
legend([h_cancer, h_tcell], {'癌细胞节点', 'T细胞节点'}, 'Location', 'best');

hold off; % 释放 hold on 状态

layout(h_plot_final, 'force'); % 尝试力导向布局，它会根据边的连接来分散节点

%% 识别最小生成树
T_mst = minspantree(G_combined); % 计算最小生成树
disp('最小生成树 T_mst:');
disp(T_mst);

% 设置节点颜色与原图一致
node_colors_mst = zeros(numnodes(T_mst), 3); % 初始化为默认颜色
for temp_i = 1:numnodes(T_mst)
    temp_nodeName = T_mst.Nodes.Name{temp_i};
    if contains(temp_nodeName, '/CancerCell')
        node_colors_mst(temp_i,:) = [1 0 0]; % 红色代表癌细胞节点
    elseif contains(temp_nodeName, '/TCell')
        node_colors_mst(temp_i,:) = [0 0 1]; % 蓝色代表 T 细胞节点
    else
        node_colors_mst(temp_i,:) = [0.5 0.5 0.5]; % 其他颜色 (理论上不应该出现)
    end
end

% 可视化最小生成树
figure;

h_plot_mst = plot(T_mst, 'NodeColor', node_colors_mst,'EdgeColor', [0.5 0.5 0.5]); % 默认灰色边

title('最小生成树');

% 为MST图添加图例
hold on;
h_cancer_mst = scatter(NaN, NaN, [], [1 0 0], 'filled');
h_tcell_mst = scatter(NaN, NaN, [], [0 0 1], 'filled');
legend([h_cancer_mst, h_tcell_mst], {'癌细胞节点', 'T细胞节点'}, 'Location', 'best');
hold off;

% 设置布局
layout(h_plot_mst, 'force'); % 尝试力导向布局

%% 找五阶邻居。edges_inter都在最后面的位置，以肺癌为例，是后27条。源节点和目标节点也很容易找到，但是这27条不一定都在最小生成树中。
%% 找一下最小生成树里面的edges_inter
edges_inter_id_in_mst=[];
for temp_i=1:count_edges_inter
    temp_index = T_mst.findedge(edges_final_source_nodes{temp_i+count_edges_intra}, edges_final_target_nodes{temp_i+count_edges_intra});
    if temp_index
        edges_inter_id_in_mst=[edges_inter_id_in_mst;temp_index];
    end
end
%% 找一下这些边对应的节点。这里区分源节点和目标节点是没有必要的
edges_inter_nodes_in_mst = T_mst.Edges.EndNodes(edges_inter_id_in_mst, :);
%T_mst.Edges 这个表有一列叫做 EndNodes，它存储了每条边的源节点和目标节点名称（在一个 1x2 的 cell 数组里）。
disp('最小生成树中细胞间边的对应节点名称:');
disp(edges_inter_nodes_in_mst);
%% 找五阶邻居 
N_degree = 5; % 定义阶数

% 获取最小生成树中的所有细胞间边
inter_edges_nodes_in_mst = T_mst.Edges.EndNodes(edges_inter_id_in_mst, :);

fprintf('正在查找并过滤 %d 阶邻居...\n', N_degree);

% 创建临时图用于计算跳数距离（所有边权重为1）
T_mst_temp_for_hops = T_mst;
T_mst_temp_for_hops.Edges.Weight = ones(numedges(T_mst), 1);

% 遍历每一条在 MST 中的细胞间边
for temp_k_edge = 1:size(inter_edges_nodes_in_mst, 1)
    source_node_full = inter_edges_nodes_in_mst{temp_k_edge, 1};
    target_node_full = inter_edges_nodes_in_mst{temp_k_edge, 2};

    % 确定哪个是癌细胞端，哪个是 T 细胞端
    is_source_cancer = contains(source_node_full, '/CancerCell');

    if is_source_cancer
        cancer_start_node_name = source_node_full;
        tcell_start_node_name = target_node_full;
    else % target_node_full 是 CancerCell
        cancer_start_node_name = target_node_full;
        tcell_start_node_name = source_node_full;
    end

    % 初始化当前通路的节点列表，包括细胞间边的两个端点
    current_path_nodes_names = {cancer_start_node_name; tcell_start_node_name};

    % 查找癌细胞端的 N 阶邻居并过滤
    cancer_start_node_id_in_mst = findnode(T_mst, cancer_start_node_name);
    if cancer_start_node_id_in_mst ~= 0
        dist_from_cancer_start = distances(T_mst_temp_for_hops, cancer_start_node_id_in_mst);

        % 找到距离 <= N_degree 的所有节点
        possible_neighbors_ids = find(dist_from_cancer_start <= N_degree & ~isinf(dist_from_cancer_start));

        for neighbor_id = possible_neighbors_ids % 注意是行向量遍历
            neighbor_name = T_mst.Nodes.Name{neighbor_id};
            % 判断邻居的细胞类型是否与癌细胞起始节点相同
            if contains(neighbor_name, '/CancerCell')
                current_path_nodes_names{end+1} = neighbor_name;
            end
        end
    end

    % 查找 T 细胞端的 N 阶邻居并过滤
    tcell_start_node_id_in_mst = findnode(T_mst, tcell_start_node_name);
    if tcell_start_node_id_in_mst ~= 0
        dist_from_tcell_start = distances(T_mst_temp_for_hops, tcell_start_node_id_in_mst);

        % 找到距离 <= N_degree 的所有节点
        possible_neighbors_ids = find(dist_from_tcell_start <= N_degree & ~isinf(dist_from_tcell_start));

        for neighbor_id = possible_neighbors_ids % 确保是行向量遍历
            neighbor_name = T_mst.Nodes.Name{neighbor_id};
            % 判断邻居的细胞类型是否与 T 细胞起始节点相同
            if contains(neighbor_name, '/TCell')
                current_path_nodes_names{end+1} = neighbor_name;
            end
        end
    end

    % 去重，获取当前通路的所有唯一节点
    current_path_nodes_names = unique(current_path_nodes_names);

    % 调试信息：输出当前通路包含的节点数量
    fprintf('通路 %d (%s - %s): 包含 %d 个节点\n', temp_k_edge, source_node_full, target_node_full, length(current_path_nodes_names));
    
    % 分别统计癌细胞节点和T细胞节点数量
    cancer_nodes_count = sum(contains(current_path_nodes_names, '/CancerCell'));
    tcell_nodes_count = sum(contains(current_path_nodes_names, '/TCell'));
    fprintf('    癌细胞节点: %d 个\n', cancer_nodes_count);
    fprintf('    T细胞节点: %d 个\n', tcell_nodes_count);

    % --- 从 T_mst 中提取包含这些节点的子图 ---
    if ~isempty(current_path_nodes_names)
        pathway_subgraph = subgraph(T_mst, current_path_nodes_names);

        % --- 计算节点颜色以便在 plot 函数中直接设置 ---
        node_colors_for_plot = zeros(numnodes(pathway_subgraph), 3);
        for i = 1:numnodes(pathway_subgraph)
            nodeName = pathway_subgraph.Nodes.Name{i};
            if contains(nodeName, '/CancerCell')
                node_colors_for_plot(i,:) = [1 0 0]; % 红色代表癌细胞节点
            elseif contains(nodeName, '/TCell')
                node_colors_for_plot(i,:) = [0 0 1]; % 蓝色代表 T 细胞节点
            else
                node_colors_for_plot(i,:) = [0.5 0.5 0.5]; % 默认灰色
            end
        end

        % 可视化这个子图
        figure;
        h_pathway_plot = plot(pathway_subgraph,'NodeLabel', {},'NodeColor', node_colors_for_plot,'EdgeColor', [0.5 0.5 0.5]);
        
        title(['细胞通讯信号通路 ', num2str(temp_k_edge), ' (来自 ', source_node_full, ' - ', target_node_full, ')']);

        % --- 高亮细胞间边 ---
        inter_edge_id_in_subgraph = pathway_subgraph.findedge(source_node_full, target_node_full);
        if inter_edge_id_in_subgraph == 0 % 如果找不到正向边，尝试反向查找
            inter_edge_id_in_subgraph = pathway_subgraph.findedge(target_node_full, source_node_full);
        end

        if inter_edge_id_in_subgraph ~= 0
            highlight(h_pathway_plot, 'Edges', inter_edge_id_in_subgraph, 'EdgeColor', [0 1 0], 'LineWidth', 2);
        end

        % --- 添加图例 ---
        hold on;
        h_cancer_legend = scatter(NaN, NaN, [], [1 0 0], 'filled');
        h_tcell_legend = scatter(NaN, NaN, [], [0 0 1], 'filled');
        h_inter_edge_legend = plot(NaN, NaN, 'Color', [0 1 0], 'LineWidth', 2);
        legend([h_cancer_legend, h_tcell_legend, h_inter_edge_legend], {'癌细胞节点', 'T细胞节点', '细胞间边'}, 'Location', 'best');
        hold off;

        layout(h_pathway_plot, 'force');
    end
end
%% 计算度中心性并保存结果，准备三种癌症放在一起比较

% 计算每个节点的绝对度中心性
degrees_for_nodes = degree(T_mst);


% 将度与节点名称关联起来
degrees_table = table(T_mst.Nodes.Name, degrees_for_nodes, 'VariableNames', {'NodeName', 'DegreeCentrality'});

% 按度中心性降序排序
sorted_degrees_table = sortrows(degrees_table, 'DegreeCentrality', 'descend');

% 度中心性可能有并列，如47~58均为8的情况。这里选择全部包含进去。

degrees_No50=sorted_degrees_table{50,2};

top_50_degrees_table = sorted_degrees_table(sorted_degrees_table.DegreeCentrality >= degrees_No50, :);

%% 计算介数中心性并保存结果，准备三种癌症放在一起比较
% 计算每个节点的介数中心性。
% 这里有两种处理方式：基于跳数和基于边权重，我认为生物学意义考虑应该基于权重计算
% 即centrality函数的默认行为
betweenness_for_nodes = centrality(T_mst, 'betweenness');

% 将介数与节点名称关联起来
betweenness_centrality_table = table(T_mst.Nodes.Name, betweenness_for_nodes, 'VariableNames', {'NodeName', 'BetweennessCentrality'});

% 按介数中心性降序排序
sorted_betweenness_table = sortrows(betweenness_centrality_table, 'BetweennessCentrality', 'descend');

% 度中心性可能有并列，如47~58均为8的情况。这里选择全部包含进去。

betweenness_No50=sorted_betweenness_table{50,2};

top_50_betweenness_table = sorted_betweenness_table(sorted_betweenness_table.BetweennessCentrality >= betweenness_No50, :);

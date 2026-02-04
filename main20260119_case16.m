%% ========== main20260119_case16 (修正计算逻辑 + 全系统/分地市双视图) ==========
% 说明：
% 1. 核心计算逻辑(STEP 2): 【已修复】补回了 0112 版本中缺失的 "最小启停时间" 和 "末端SOC" 约束。
%    现在计算结果应与 main20260112_case16.m 完全一致。
% 2. 可视化(STEP 3): 包含全省总览(4子图) 和 分地市详情(4子图)。
% ===========================================================================

clc; clear; close all; warning off;

%% ========== STEP 1: 初始化与数据准备 ==========
% 1. 导入基础数据
try
    mpc = loadcase('case16'); 
    load Newfen16.mat;       
    load S2.mat;             
catch
    error('缺少数据文件: case16.m, Newfen16.mat 或 S2.mat');
end

% 2. 数据预处理
FullYear_Points = 8760;
if size(Newfen16,1) < FullYear_Points || size(S2,1) < FullYear_Points
    if size(Newfen16,2) >= FullYear_Points
        Newfen16 = Newfen16'; S2 = S2';
    else
        error('输入数据长度不足 8760 小时');
    end
end

P_New_Full = Newfen16(1:FullYear_Points, :)'; 
P_Load_Full = S2(1:FullYear_Points, :)';      

% 数据清洗
if any(isnan(P_New_Full(:))), P_New_Full(isnan(P_New_Full)) = 0; end
if any(isnan(P_Load_Full(:))), P_Load_Full = fillmissing(P_Load_Full, 'linear', 2); end

% 3. 系统参数设定
T_step = 168;            
Total_Steps = floor(FullYear_Points / T_step); 

% --- 省际交换参数 ---
Tie_Bus_Idx = 1; 
Tie_Line_Cap = 17581.7052;     
Limit_Import = 7100;  
Limit_Export = 3500;

% --- 储能参数 ---
SOC_max_raw = [400,433.5,602,400,400,306,361,308,400,468.46,750,400,382.4,410,400,400];
Target_Total_SOC = 3092.36; 
Scale_Factor = Target_Total_SOC / sum(SOC_max_raw);
SOC_max = SOC_max_raw * Scale_Factor; 

SOC_min = SOC_max * 0.05; 
Pmax_storage = SOC_max * 1; 
charge_eff = 1; discharge_eff = 1; delta = 0.01;

% 发电机与网络参数
n_bus = size(mpc.bus, 1); 
n_gen = size(mpc.gen, 1); 
n_branch = size(mpc.branch, 1);
ramp_up = mpc.gen(:, 19); ramp_down = mpc.gen(:, 19);
Pmax_gen = mpc.gen(:, 9); Pmin_gen = mpc.gen(:, 10);
Pmax_branch = mpc.branch(:, 6); Pmin_branch = -Pmax_branch;

B_dc = makeBdc(mpc);
gen2bus = sparse(mpc.gen(:, 1), 1:n_gen, 1, n_bus, n_gen);

% 4. 初始化结果存储
Res_P_gen = []; Res_P_Newq = []; Res_SOC = []; Res_P_shed = [];
Res_P_charge = []; Res_P_discharge = [];
Res_P_flow = []; Res_P_tie = []; % 记录联络线

% 状态传递
Last_SOC = []; Last_P_gen = []; Last_u_gen = [];    

%% ========== STEP 2: 滚动优化 (已修正约束) ==========

Target_Start_Week = 52;   % 示例: 第52周
Target_End_Week   = 52;   

if Target_Start_Week < 1, Target_Start_Week = 1; end
if Target_End_Week > Total_Steps, Target_End_Week = Total_Steps; end

Weight_Curtail = 100;   
Weight_Shed    = 1e6;   
Weight_Import  = 3;     
Weight_Gen     = 0.1;   
Weight_Charge  = 0.5;   

fprintf('>> 计算范围：第 %d 周 -> 第 %d 周 (已包含启停与末端SOC约束)\n', Target_Start_Week, Target_End_Week);

for step = Target_Start_Week : Target_End_Week
    fprintf('正在计算第 %d 周 ... ', step);
    
    idx_start = (step - 1) * T_step + 1;
    idx_end = step * T_step;
    T = T_step;
    
    P_New_curr = P_New_Full(:, idx_start:idx_end);
    P_Load_curr = P_Load_Full(:, idx_start:idx_end);
    
    % --- 变量定义 ---
    P_gen = sdpvar(n_gen, T);
    P_Newq = sdpvar(n_bus, T);      
    SOC = sdpvar(n_bus, T);         
    theta = sdpvar(n_bus, T);       
    P_s_c = sdpvar(n_bus, T, 'full'); 
    P_s_d = sdpvar(n_bus, T, 'full');
    u_s = binvar(n_bus, T, 'full');
    P_flow = sdpvar(n_branch, T);   
    u_gen = binvar(n_gen, T, 'full');
    S_gen = binvar(n_gen, T, 'full'); 
    R_gen = binvar(n_gen, T, 'full'); 
    
    P_tie_in = sdpvar(1, T);  
    P_tie_out = sdpvar(1, T); 
    
    P_shed = sdpvar(n_bus, T);      
    Slack_ramp_up = sdpvar(n_gen, 1);  
    Slack_ramp_down = sdpvar(n_gen, 1);
    
    P_gen_bus = gen2bus * P_gen;
    
    Constraints = [];
    
    % 1. 初始状态
    if step == Target_Start_Week
        Constraints = [Constraints, SOC(:, 1) == SOC_min'];
        Constraints = [Constraints, Slack_ramp_up == 0, Slack_ramp_down == 0];
    else
        Constraints = [Constraints, SOC(:,1) == Last_SOC * (1 - delta) + (P_s_c(:,1) * charge_eff - P_s_d(:,1) / discharge_eff)];
        Constraints = [Constraints, P_gen(:,1) - Last_P_gen <= ramp_up + Slack_ramp_up];
        Constraints = [Constraints, Last_P_gen - P_gen(:,1) <= ramp_down + Slack_ramp_down];
        Constraints = [Constraints, Slack_ramp_up >= 0, Slack_ramp_down >= 0];
        Constraints = [Constraints, S_gen(:,1) >= u_gen(:,1) - Last_u_gen];
        Constraints = [Constraints, R_gen(:,1) >= Last_u_gen - u_gen(:,1)];
    end
    
    % 2. 节点功率平衡
    for t = 1:T
        for i = 1:n_bus
            idx_from = find(mpc.branch(:, 1) == i);
            idx_to   = find(mpc.branch(:, 2) == i);
            net_inflow_val = sum(P_flow(idx_to, t)) - sum(P_flow(idx_from, t));
            
            Term_Tie = 0;
            if i == Tie_Bus_Idx
                Term_Tie = P_tie_in(t) - P_tie_out(t); 
            end
            
            Constraints = [Constraints, ...
                P_gen_bus(i,t) + P_New_curr(i,t) - P_Newq(i,t) + ...
                (P_s_d(i,t) - P_s_c(i,t)) + net_inflow_val + Term_Tie + P_shed(i,t) == P_Load_curr(i,t)];
        end
    end
    
    % 3. 物理约束
    Constraints = [Constraints, 0 <= P_tie_in <= Limit_Import];
    Constraints = [Constraints, 0 <= P_tie_out <= Limit_Export];
    Constraints = [Constraints, P_shed >= 0];
    Constraints = [Constraints, repmat(Pmin_branch, 1, T) <= P_flow <= repmat(Pmax_branch, 1, T)];
    
%     for br = 1:n_branch
%         f = mpc.branch(br, 1); t_node = mpc.branch(br, 2); x = mpc.branch(br, 4);
%         Constraints = [Constraints, P_flow(br, :) == (theta(f, :) - theta(t_node, :)) / x];
%     end
%     Constraints = [Constraints, theta(1, :) == 0]; 
    
    Constraints = [Constraints, repmat(SOC_min', 1, T) <= SOC <= repmat(SOC_max', 1, T)];
    Pmax_store_mat = repmat(Pmax_storage', 1, T);
    Constraints = [Constraints, 0 <= P_s_c <= Pmax_store_mat .* u_s];
    Constraints = [Constraints, 0 <= P_s_d <= Pmax_store_mat .* (1 - u_s)];
    Constraints = [Constraints, SOC(:,2:T) == SOC(:,1:T-1)*(1-delta) + (P_s_c(:,2:T)*charge_eff - P_s_d(:,2:T)/discharge_eff)];
    
    % 【修复1】 补回储能末端约束 (与0112保持一致)
    Constraints = [Constraints, SOC(:,T) >= 0.2 * SOC_max'];

    Constraints = [Constraints, repmat(Pmin_gen, 1, T) .* u_gen <= P_gen <= repmat(Pmax_gen, 1, T) .* u_gen];
    Constraints = [Constraints, P_gen(:,2:T) - P_gen(:,1:T-1) <= repmat(ramp_up, 1, T-1)];
    Constraints = [Constraints, P_gen(:,1:T-1) - P_gen(:,2:T) <= repmat(ramp_down, 1, T-1)];
    Constraints = [Constraints, S_gen(:,2:T) >= u_gen(:,2:T) - u_gen(:,1:T-1)];
    Constraints = [Constraints, R_gen(:,2:T) >= u_gen(:,1:T-1) - u_gen(:,2:T)];

    % 【修复2】 补回机组最小启停时间约束 (与0112保持一致)
    T_on = 12; T_off = 12; 
    for t = 1:T-T_on+1, Constraints = [Constraints, sum(u_gen(:, t:t+T_on-1), 2) >= T_on * S_gen(:, t)]; end
    for t = 1:T-T_off+1, Constraints = [Constraints, sum(1 - u_gen(:, t:t+T_off-1), 2) >= T_off * R_gen(:, t)]; end
    
    Constraints = [Constraints, 0 <= P_Newq <= max(P_New_curr, 0)];
    
    total_cap = sum(Pmax_gen);
    for t = 1:T
        Constraints = [Constraints, total_cap - sum(P_gen(:,t)) + sum(P_shed(:,t)) >= ...
            sum(P_Load_curr(:,t))*0.05 + sum(P_New_curr(:,t))*0.2];
    end
    
    % --- 目标函数 ---
    Cost_Newq = Weight_Curtail * sum(sum(P_Newq));
    Penalty = Weight_Shed * sum(sum(P_shed)) + 1e5 * sum(Slack_ramp_up + Slack_ramp_down);
    Cost_Op = Weight_Import * sum(P_tie_in) + Weight_Gen * sum(sum(P_gen));
    Cost_Charge = -Weight_Charge * sum(sum(P_s_c)); 

    Objective = Cost_Newq + Penalty + Cost_Op + Cost_Charge;

    options = sdpsettings('solver', 'cplex', 'verbose', 0, 'cplex.timelimit', 100);
    sol = optimize(Constraints, Objective, options);
    
    if sol.problem == 0 || sol.problem == 3
        Res_P_gen = [Res_P_gen, value(P_gen)];
        Res_P_Newq = [Res_P_Newq, value(P_Newq)];
        Res_SOC = [Res_SOC, value(SOC)];
        Res_P_shed = [Res_P_shed, value(P_shed)];
        Res_P_charge = [Res_P_charge, value(P_s_c)];
        Res_P_discharge = [Res_P_discharge, value(P_s_d)];
        % 【必须保存】用于后续地市级功率平衡计算
        Res_P_flow = [Res_P_flow, value(P_flow)];
        Res_P_tie = [Res_P_tie, value(P_tie_in - P_tie_out)];
        
        Last_SOC = value(SOC(:, end));
        Last_P_gen = value(P_gen(:, end));
        Last_u_gen = value(u_gen(:, end));
        fprintf('成功. Obj=%.2f\n', value(Objective));
    else
        fprintf('失败 (Code %d).\n', sol.problem);
        break;
    end
end

%% ========== STEP 3-A: 结果可视化 (视图1: 全省系统级总览) ==========
% 代码来源: main20260112_case16.m
% =================================================================

if ~isempty(Res_P_gen)
    
    Real_Start_Hour = (Target_Start_Week - 1) * T_step + 1;
    Num_Points = size(Res_P_Newq, 2);
    Time_Axis = Real_Start_Hour : (Real_Start_Hour + Num_Points - 1);
    
    Data_Load       = sum(P_Load_Full(:, (Target_Start_Week-1)*T_step+1 : (Target_Start_Week-1)*T_step+Num_Points), 1);
    Data_Gen_Total  = sum(Res_P_gen, 1); 
    Data_New_Total  = sum(P_New_Full(:, (Target_Start_Week-1)*T_step+1 : (Target_Start_Week-1)*T_step+Num_Points), 1);
    Data_Newq_Total = sum(Res_P_Newq, 1);
    Data_New_Used   = Data_New_Total - Data_Newq_Total; 
    Data_Shed_Total = sum(Res_P_shed, 1);
    
    Data_Storage_Net = sum(Res_P_discharge - Res_P_charge, 1); 
    Data_Tie_Net     = Res_P_tie; 
    Data_Supply_Verify = Data_Gen_Total + Data_New_Used + Data_Storage_Net + Data_Tie_Net + Data_Shed_Total;

    figure('Name', 'Whole System Analysis', 'Position', [50, 50, 1000, 800], 'Color', 'w'); 
    
    % === [1] 全要素源荷平衡 ===
    subplot(4,1,1);
    hold on;
    h_tie = area(Time_Axis, Data_Tie_Net, 'FaceColor', 'c', 'EdgeColor', 'none', 'FaceAlpha', 0.4);
    h_store = area(Time_Axis, Data_Storage_Net, 'FaceColor', 'm', 'EdgeColor', 'none', 'FaceAlpha', 0.4);
    h_gen = plot(Time_Axis, Data_Gen_Total, 'b', 'LineWidth', 1.2);
    h_new = plot(Time_Axis, Data_New_Used, 'g', 'LineWidth', 1.2);
    h_load = plot(Time_Axis, Data_Load, 'k', 'LineWidth', 1.8);
    h_verify = plot(Time_Axis, Data_Supply_Verify, 'r--', 'LineWidth', 1.5);
    
    yline(0, 'k-', 'LineWidth', 0.5); 
    ylabel('功率 (MW)');
    title(sprintf('【全省总览】电力平衡 (经济调度结果)'));
    grid on; xlim([Time_Axis(1), Time_Axis(end)]);
    xticks(Time_Axis(1) : 24 : Time_Axis(end)); xtickangle(0);
    
    legend([h_load, h_verify, h_gen, h_new, h_tie, h_store], ...
           {'全省负荷', '平衡验证', '火电出力', '新能源消纳', '省际交换(净)', '储能出力(净)'}, ...
           'Location', 'NorthOutside', 'Orientation', 'horizontal');
    hold off;

    % === [2] 联络线细节 ===
    subplot(4,1,2);
    hold on;
    area(Time_Axis, max(Data_Tie_Net, 0), 'FaceColor', '#0072BD', 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    area(Time_Axis, min(Data_Tie_Net, 0), 'FaceColor', '#7E2F8E', 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    yline(Limit_Import, 'k--', 'Max'); yline(-Limit_Export, 'k--', 'Min');
    ylabel('联络线 (MW)'); title('省际交换详情');
    grid on; xlim([Time_Axis(1), Time_Axis(end)]);
    xticks(Time_Axis(1) : 24 : Time_Axis(end));
    hold off;

    % === [3] 储能细节 ===
    subplot(4,1,3);
    hold on;
    area(Time_Axis, sum(Res_P_discharge,1), 'FaceColor', '#77AC30', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    area(Time_Axis, -sum(Res_P_charge,1), 'FaceColor', '#D95319', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    ylabel('储能 (MW)'); title('全系统储能动作');
    grid on; xlim([Time_Axis(1), Time_Axis(end)]);
    xticks(Time_Axis(1) : 24 : Time_Axis(end));
    hold off;
    
    % === [4] 弃电 ===
    subplot(4,1,4);
    area(Time_Axis, Data_Newq_Total, 'FaceColor', 'r', 'FaceAlpha', 0.5);
    ylabel('弃电 (MW)'); xlabel('时间 (h)');
    title(sprintf('新能源弃电总量: %.2f MWh', sum(Data_Newq_Total)));
    grid on; xlim([Time_Axis(1), Time_Axis(end)]);
    xticks(Time_Axis(1) : 24 : Time_Axis(end));
    
    % --- [全省] 深度诊断报告 ---
    fprintf('\n========== [全省] 弃电顶峰深度诊断报告 ==========\n');
    [max_curtail, max_idx_local] = max(Data_Newq_Total);
    target_hour = Time_Axis(max_idx_local);
    
    if max_curtail < 1
        fprintf('系统中几乎没有弃电，运行完美！\n');
    else
        fprintf('检测到最大弃电发生在时刻: %d (弃电量: %.2f MW)\n', target_hour, max_curtail);
        % 原因 A: 储能
        Total_SOC_Current = sum(Res_SOC(:, max_idx_local));
        Total_SOC_Cap = sum(SOC_max);
        SOC_Ratio = Total_SOC_Current / Total_SOC_Cap;
        fprintf('  [储能状态] 当前总电量: %.1f MWh (%.1f%%)\n', Total_SOC_Current, SOC_Ratio*100);
        if SOC_Ratio > 0.95
            fprintf('  >>> 诊断结果: 储能已满！(SOC接近上限)，无法继续充电消纳。\n');
        else
            fprintf('  >>> 诊断结果: 储能未满，可能有其他限制。\n');
        end
        % 原因 B: 火电爬坡
        if max_idx_local > 1
            P_gen_now = sum(Res_P_gen(:, max_idx_local));
            P_gen_prev = sum(Res_P_gen(:, max_idx_local-1));
            P_min_total = sum(Pmin_gen);
            Ramp_Down_Total = sum(ramp_down);
            Actual_Drop = P_gen_prev - P_gen_now;
            fprintf('  [火电状态] 当前出力: %.1f MW (最小允许: %.1f MW)\n', P_gen_now, P_min_total);
            if Actual_Drop >= Ramp_Down_Total * 0.95
                fprintf('  >>> 诊断结果: 火电被“爬坡约束”卡住！\n');
            elseif P_gen_now <= P_min_total * 1.05
                 fprintf('  >>> 诊断结果: 火电已压至最小出力 (Pmin)。\n');
            end
        end
        % 原因 C: 阻塞
        P_flow_now = Res_P_flow(:, max_idx_local);
        congested_lines = find(abs(P_flow_now) >= Pmax_branch * 0.99);
        if ~isempty(congested_lines)
            fprintf('  [网络状态] 发现 %d 条线路发生阻塞！\n', length(congested_lines));
            fprintf('  >>> 诊断结果: 电网阻塞导致功率无法送出，只能就地弃电。\n');
        end
    end
end

%% ========== STEP 3-B: 结果可视化 (视图2: 分地市详情 - 4子图风格) ==========
% =========================================================================

% 【核心控制区】修改此数字 (1-16) 以查看不同地市
Target_City_ID = 8;  % 当前展示的地市编号
% ========================================================

if ~isempty(Res_P_gen)
    fprintf('\n========== [地市 %d] 详细运行图表生成中... ==========\n', Target_City_ID);
    
    % --- 1. 数据提取 (保持不变) ---
    Num_Points = size(Res_P_Newq, 2);
    Time_Axis = 1:Num_Points;
    Start_Idx = (Target_Start_Week-1)*T_step + 1;
    End_Idx   = (Target_End_Week)*T_step;
    if End_Idx > size(P_Load_Full, 2), End_Idx = size(P_Load_Full, 2); end
    
    Data_City_Load = P_Load_Full(Target_City_ID, Start_Idx:End_Idx);
    Data_City_New_Raw = P_New_Full(Target_City_ID, Start_Idx:End_Idx);
    
    Data_City_Curtail = Res_P_Newq(Target_City_ID, :);
    Data_City_New_Used = Data_City_New_Raw - Data_City_Curtail;
    
    gen_indices = find(mpc.gen(:, 1) == Target_City_ID);
    if ~isempty(gen_indices)
        Data_City_Gen = sum(Res_P_gen(gen_indices, :), 1);
    else
        Data_City_Gen = zeros(1, Num_Points);
    end
    
    Data_City_Charge = Res_P_charge(Target_City_ID, :);
    Data_City_Discharge = Res_P_discharge(Target_City_ID, :);
    Data_City_Storage_Net = Data_City_Discharge - Data_City_Charge;
    
    Data_City_Shed = Res_P_shed(Target_City_ID, :);
    
    idx_from = find(mpc.branch(:, 1) == Target_City_ID); 
    idx_to   = find(mpc.branch(:, 2) == Target_City_ID); 
    Flow_In_Sum  = sum(Res_P_flow(idx_to, :), 1);
    Flow_Out_Sum = sum(Res_P_flow(idx_from, :), 1);
    Data_City_Network_Net = Flow_In_Sum - Flow_Out_Sum; 
    
    Data_City_Tie = zeros(1, Num_Points);
    if Target_City_ID == Tie_Bus_Idx
        Data_City_Tie = Res_P_tie; 
    end
    
    % 计算地市级的“外部交换总和” (省网 + 联络线)
    Data_City_Exchange_Total = Data_City_Network_Net + Data_City_Tie;
    
    % 计算地市级的“供给验证” (源 + 储 + 外来 + 切负荷)
    Data_City_Supply_Verify = Data_City_Gen + Data_City_New_Used + ...
                              Data_City_Storage_Net + Data_City_Exchange_Total + Data_City_Shed;

    % --- 2. 绘图 (4子图风格) ---
    figure('Name', sprintf('City %d Analysis', Target_City_ID), 'Color', 'w', 'Position', [150, 50, 1000, 800]);
    
    % [子图 1] 功率平衡
    subplot(4,1,1); hold on; grid on;
    h_ex = area(Time_Axis, Data_City_Exchange_Total, 'FaceColor', 'c', 'EdgeColor', 'none', 'FaceAlpha', 0.4);
    h_sto = area(Time_Axis, Data_City_Storage_Net, 'FaceColor', 'm', 'EdgeColor', 'none', 'FaceAlpha', 0.4);
    h_gen = plot(Time_Axis, Data_City_Gen, 'b', 'LineWidth', 1.2);
    h_new = plot(Time_Axis, Data_City_New_Used, 'g', 'LineWidth', 1.2);
    h_load = plot(Time_Axis, Data_City_Load, 'k', 'LineWidth', 1.8);
    h_ver = plot(Time_Axis, Data_City_Supply_Verify, 'r--', 'LineWidth', 1.5);
    
    yline(0, 'k-', 'LineWidth', 0.5); 
    legend([h_load, h_ver, h_gen, h_new, h_ex, h_sto], ...
           {'本地负荷', '平衡验证', '本地火电', '新能源实发', '外部交换(净)', '储能(净)'}, ...
           'Location', 'NorthOutside', 'Orientation', 'horizontal');
    title(sprintf('【地市 %d】电力平衡 (Load vs Supply)', Target_City_ID));
    ylabel('功率 (MW)'); xlim([1, Num_Points]);
    
    % [子图 2] 外部交换详情 (模仿联络线图)
    subplot(4,1,2); hold on; grid on;
    % 将交换功率拆分为受入(正)和送出(负)
    area(Time_Axis, max(Data_City_Exchange_Total, 0), 'FaceColor', '#0072BD', 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    area(Time_Axis, min(Data_City_Exchange_Total, 0), 'FaceColor', '#7E2F8E', 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    yline(0, 'k-');
    title(sprintf('【地市 %d】外部交换详情 (省网+联络线)', Target_City_ID));
    ylabel('交换功率 (MW)'); xlim([1, Num_Points]);
    legend('受入(Import)', '送出(Export)', 'Location', 'NorthOutside', 'Orientation', 'horizontal');
    
    % [子图 3] 储能动作详情
    subplot(4,1,3); hold on; grid on;
    area(Time_Axis, Data_City_Discharge, 'FaceColor', '#77AC30', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    area(Time_Axis, -Data_City_Charge, 'FaceColor', '#D95319', 'EdgeColor', 'none', 'FaceAlpha', 0.6);
    yline(0, 'k-');
    title(sprintf('【地市 %d】本地储能动作', Target_City_ID));
    ylabel('充放电 (MW)'); xlim([1, Num_Points]);
    legend('放电', '充电', 'Location', 'NorthOutside', 'Orientation', 'horizontal');
    
%     % [子图 4] 弃电分析
%     subplot(4,1,4); hold on; grid on;
%     area(Time_Axis, Data_City_New_Raw, 'FaceColor', [0.5 0.9 0.5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
%     area(Time_Axis, Data_City_Curtail, 'FaceColor', 'r', 'FaceAlpha', 0.6, 'EdgeColor', 'none');
%     curtail_rate = sum(Data_City_Curtail) / sum(Data_City_New_Raw) * 100;
%     if isnan(curtail_rate), curtail_rate = 0; end
%     title(sprintf('【地市 %d】新能源消纳 (弃电率: %.2f%%)', Target_City_ID, curtail_rate));
%     ylabel('功率 (MW)'); xlabel('时间 (h)'); xlim([1, Num_Points]);
%     legend('理论新能源', '弃电量', 'Location', 'NorthOutside', 'Orientation', 'horizontal');

% [子图 4] 弃电分析 (双Y轴：左轴功率，右轴弃电率)
    subplot(4,1,4); 
    
    % --- 左轴：展示功率量 (MW) ---
    yyaxis left; 
    hold on; grid on;
    h_raw = area(Time_Axis, Data_City_New_Raw, 'FaceColor', [0.5 0.9 0.5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    h_cur = area(Time_Axis, Data_City_Curtail, 'FaceColor', 'r', 'FaceAlpha', 0.6, 'EdgeColor', 'none');
    ylabel('功率 (MW)');
    
    % --- 右轴：展示弃电率曲线 (%) ---
    yyaxis right;
    Inst_Rate = zeros(size(Data_City_Curtail));
    valid_idx = Data_City_New_Raw > 0.1; % 避免除以零
    Inst_Rate(valid_idx) = (Data_City_Curtail(valid_idx) ./ Data_City_New_Raw(valid_idx)) * 100;
    
    h_rate = plot(Time_Axis, Inst_Rate, 'b-', 'LineWidth', 1.0);
    ylabel('瞬时弃电率 (%)');
    ylim([0, 110]); % 0-100% 范围，留出一点空间
    
    % --- 标题与图例 (已修改) ---
    Total_Curtail_MWh = sum(Data_City_Curtail); 
    title(sprintf('【地市 %d】新能源消纳 (总弃电量: %.2f MWh)', Target_City_ID, Total_Curtail_MWh));
    xlabel('时间 (h)'); xlim([1, Num_Points]);
    legend([h_raw, h_cur, h_rate], {'理论新能源(MW)', '弃电量(MW)', '瞬时弃电率(%)'}, ...
           'Location', 'NorthOutside', 'Orientation', 'horizontal');
    
    %% --- [地市] 深度诊断报告 ---
    fprintf('\n========== [地市 %d] 深度诊断报告 ==========\n', Target_City_ID);
    [max_curtail, max_idx_local] = max(Data_City_Curtail);
    target_hour = Time_Axis(max_idx_local);
    
    if max_curtail < 0.1
        fprintf('该地市几乎没有弃电，运行良好！\n');
    else
        fprintf('检测到最大弃电发生在时刻: %d (弃电量: %.2f MW)\n', target_hour, max_curtail);
        % 原因 A: 储能
        Local_SOC_Max = SOC_max(Target_City_ID);
        Local_SOC_Current = Res_SOC(Target_City_ID, max_idx_local);
        Local_SOC_Ratio = Local_SOC_Current / Local_SOC_Max;
        fprintf('  [本地储能] 当前电量: %.1f MWh (%.1f%%)\n', Local_SOC_Current, Local_SOC_Ratio*100);
        if Local_SOC_Ratio > 0.95
            fprintf('  >>> 诊断结果: 本地储能已满！无法继续充电消纳。\n');
        end
        % 原因 B: 火电
        if max_idx_local > 1 && ~isempty(gen_indices)
            P_gen_now = Data_City_Gen(max_idx_local);
            P_gen_prev = Data_City_Gen(max_idx_local-1);
            P_min_total = sum(Pmin_gen(gen_indices));
            Ramp_Down_Total = sum(ramp_down(gen_indices));
            Actual_Drop = P_gen_prev - P_gen_now;
            fprintf('  [本地火电] 当前出力: %.1f MW (最小允许: %.1f MW)\n', P_gen_now, P_min_total);
            if Actual_Drop >= Ramp_Down_Total * 0.95
                fprintf('  >>> 诊断结果: 火电被“爬坡约束”卡住！\n');
            elseif P_gen_now <= P_min_total * 1.05
                 fprintf('  >>> 诊断结果: 火电已压至最小出力 (Pmin)。\n');
            end
        end
        % 原因 C: 线路
        connected_lines = [find(mpc.branch(:,1) == Target_City_ID); find(mpc.branch(:,2) == Target_City_ID)];
        P_flow_now = Res_P_flow(:, max_idx_local);
        congested_local = [];
        for k = 1:length(connected_lines)
            br_idx = connected_lines(k);
            if abs(P_flow_now(br_idx)) >= Pmax_branch(br_idx) * 0.99
                congested_local = [congested_local, br_idx];
            end
        end
        if ~isempty(congested_local)
            fprintf('  [网络状态] 连接该地市的线路中，有 %d 条发生阻塞！\n', length(congested_local));
            fprintf('  >>> 诊断结果: 电网阻塞导致功率无法外送。\n');
        end
    end
    fprintf('==========================================\n');
else
    disp('无结果可展示');
end
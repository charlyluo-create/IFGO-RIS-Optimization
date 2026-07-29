clc;
clear;
close all;

% ===================== 1. 主代码：参数初始化（MISO-DL-MU模型）=====================
% 随机种子
seed = 124; 
stm = RandStream('swb2712','Seed',seed);
RandStream.setGlobalStream(stm);

% ---------------------- 系统核心参数----------------------
N = 80;                 % IRS反射单元数
M = 8;                  % AP天线数
K = 8;                  % 用户数
C0_dB = -30;            % 参考距离d0=1m路径损耗
C0 = 10^(C0_dB / 10);   % 线性化路径损耗

% 噪声功率（文档2：10GHz带宽+12dB噪声系数）
sigma_k_squared_dBm = -80;  % 直接指定噪声功率为-80 dBm
sigma_k_squared = 10^(sigma_k_squared_dBm / 10) / 1000;  % 线性化并转瓦特（转换逻辑不变）

% 空间参数
d0 = 51;             % AP-IRS距离(m)（d0=50m）
d1 = 20;             % AP周围用户的分布半径(m)
d2 = 3;              % IRS周围用户的分布半径(m)

% ---------------------- 信道参数----------------------
alpha_AI = 2.8;         % AP-IRS路径损耗因子（LoS场景，文档1）
alpha_IU = 2.8;         % IRS-用户路径损耗因子（瑞利衰落，文档1）
alpha_AU = 3.5;         % AP-用户路径损耗因子（瑞利衰落，文档1）

beta_AI = 1e10;            % AP-IRS莱斯因子（瑞利：β=3）
beta_IU = 3;            % IRS-用户莱斯因子（瑞利：β=3）
beta_AU = 0;            % AP-用户莱斯因子（瑞利：β=0）

% 物理参数（文档2：2.4GHz载波）
c = 3e8;                % 光速(m/s)
fc = 2.4e9;             % 载波频率(Hz)
lambda = c / fc;        % 波长(m) ≈ 0.125m

%% ---------------------- 优化目标----------------------
gamma_dB = 8;           % SINR阈值（文档2：mMTC≥5dB，留3dB裕量）
gamma_linear = 10^(gamma_dB / 10);  % 线性化阈值

% ---------------------- 元启发算法参数----------------------
NP = 300;               % 种群大小
MaxGen = 50000;          % 最大迭代次数（文档1：充分探索解空间）
Max_nfe = NP * MaxGen;  % 最大评估次数
D = N + 2*M*K;          % 优化维度：N相位 + 2*M*K波束成形实虚部
% 边界矩阵
Xmin = [zeros(1, N), -10*ones(1, 2*M*K)];  % 相位[0,2π]，W[-10,10]
Xmax = [2*pi*ones(1, N), 10*ones(1, 2*M*K)];

% ===================== 2. 主代码：信道生成=====================
% % ---------------------- AP-IRS信道G----------------------
% AP阵列坐标（ULA，x轴，中心(0,0,0)）
AP_pos = zeros(M, 3);
for m = 1:M
    AP_pos(m, :) = [(m-1)*lambda/2 - (M-1)*lambda/4, 0, 0];
end

% IRS阵列坐标（URA，x-z平面，中心(0, d0_AI, 0)）
N_x = 4;                % x轴单元数（N_x=4）
N_z = N / N_x;          % z轴单元数（12）
IRS_pos = zeros(N, 3);
for x = 0:N_x-1
    for z = 0:N_z-1
        idx = x*N_z + z + 1;
        IRS_pos(idx, :) = [d0, ...
                          x*lambda/2 - (N_x-1)*lambda/4, ...                         
                          z*lambda/2 - (N_z-1)*lambda/4];
    end
end

% 路径损耗与莱斯信道（LoS+NLoS）
d_AI = norm(mean(AP_pos) - mean(IRS_pos));  % 距离计算
eta_AP_IRS = C0 * (d_AI / 1)^(-alpha_AI);  % 路径损耗公式
theta_AoD = pi/4;                           % 到达角（45°，LoS场景）
% AP相位响应
AP_phase = exp(1i*2*pi*AP_pos(:,1)*sin(theta_AoD)/lambda);
% IRS相位响应
IRS_phase = exp(1i*2*pi*(IRS_pos(:,1)*sin(theta_AoD) + IRS_pos(:,3)*cos(theta_AoD))/lambda);
G_LoS = IRS_phase * AP_phase';  % 矩阵乘法
G = sqrt(eta_AP_IRS) * G_LoS;   % AP-IRS信道

% ---------------------- 用户信道（Hrk: K×N，Hdk: K×M）----------------------
Hrk = zeros(K, N);      % IRS→用户k信道
Hdk = zeros(K, M);      % AP→用户k信道
for k = 1:K
    % 用户位置计算
    if mod(k, 2) == 1  % 奇数用户（1、3、5、7）：围绕AP分布
        % 4个用户均匀分布在AP周围，角度间隔π/2
        angle = ((k+1)/2 - 1) * 2*pi/4;  % 角度计算适配1、3、5、7
        user_pos = [d1 * cos(angle), d1 * sin(angle), 0];  % 高度固定为0
    else  % 偶数用户（2、4、6、8）：围绕IRS分布
        % 4个用户均匀分布在IRS周围，角度间隔π/2
        angle = (k/2 - 1) * 2*pi/4;  % 角度计算适配2、4、6、8
        user_pos = [d0 + d2 * cos(angle), d2 * sin(angle), 0];  % 高度固定为0
    end
    
    % 1. IRS→用户k信道Hrk（h_rk^H）
    d_IU = norm(mean(IRS_pos) - user_pos);  % IRS到用户的距离
    eta_IU = C0 * (d_IU / 1)^(-alpha_IU);   % 路径损耗
    Hrk_LoS = exp(1i*2*pi*(IRS_pos(:,1)*sin(theta_AoD) + IRS_pos(:,3)*cos(theta_AoD))/lambda).';
    Hrk_NLoS = (randn(1, N) + 1i*randn(1, N))/sqrt(2);
    Hrk(k, :) = sqrt(eta_IU) * (sqrt(beta_IU/(1+beta_IU))*Hrk_LoS + sqrt(1/(1+beta_IU))*Hrk_NLoS);
    
    % 2. AP→用户k信道Hdk（h_dk^H）
    d_AU = norm(mean(AP_pos) - user_pos);  % AP到用户的距离
    eta_AU = C0 * (d_AU / 1)^(-alpha_AU);   % 路径损耗
    Hdk(k, :) = sqrt(eta_AU) * (randn(1, M) + 1i*randn(1, M))/sqrt(2);
end

% ===================== 3. 主代码：调用优化器=====================
% 适应度函数句柄
fitness_handle = @(pop) fitness_pop(pop, G, Hrk, Hdk, K, N, M, sigma_k_squared, gamma_linear);

% 调用IFGO算法
fprintf('IFGO算法开始优化...\n');
[gbest, gbestval, fitcount, RecordT, power_history] = IFGO_func_power(...
    fitness_handle, D, NP, Max_nfe, Xmin, Xmax, M, K, N, gamma_linear);

% ===================== 4. 主代码：结果分析=====================
% 解析最优解
theta_best = gbest(1:N);
W_real_best = reshape(gbest(N+1:N+M*K), M, K);
W_imag_best = reshape(gbest(N+M*K+1:end), M, K);
W_best = W_real_best + 1i*W_imag_best;

% 计算总功率（目标函数）
total_power_best = sum(vecnorm(W_best, 2, 1).^2);
total_power_best_dBm = 10*log10(total_power_best*1000);

% 验证各用户SINR（约束）
Theta_best = diag(exp(1i*theta_best));  % IRS反射矩阵
SINR_list = zeros(1, K);
for k = 1:K
    h_eq = Hrk(k, :) * Theta_best * G + Hdk(k, :);  % 等效信道
    signal = abs(h_eq * W_best(:, k))^2;
    interference = 0;
    for j = 1:K
        if j ~= k
            interference = interference + abs(h_eq * W_best(:, j))^2;
        end
    end
    SINR_linear = signal / (interference + sigma_k_squared);
    SINR_list(k) = 10*log10(SINR_linear);
end

% 输出结果（文档2格式）
fprintf('\n====== IFGO算法优化结果验证======\n');
fprintf('1. 最优总发射功率: %.2f dBm (线性值: %.6f W)\n', total_power_best_dBm, total_power_best);
fprintf('2. 最优适应度值: %.4e\n', gbestval);
fprintf('3. 函数评估次数: %d\n', fitcount);
fprintf('4. 优化总耗时: %.2f秒\n', RecordT);
fprintf('5. 各用户SINR（阈值=%.1f dB）:\n', gamma_dB);
for k = 1:K
    fprintf('   用户%d: %.2f dB\n', k, SINR_list(k));
end

% ===================== 5. 主代码：结果可视化=====================
% 5.1 功率优化曲线
figure('Position', [100, 100, 800, 600]);
hold on; grid on; box on;
plot(1:MaxGen, 10*log10(power_history*1000), 'b-', 'LineWidth', 2);
xlabel('迭代次数', 'FontSize', 14);
ylabel('历史最优总发射功率 (dBm)', 'FontSize', 14);
title('基于IFGO算法的功率优化曲线', 'FontSize', 16);
plot(1, 10*log10(power_history(1)*1000), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
plot(MaxGen, 10*log10(power_history(end)*1000), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
legend('功率优化曲线', '初始功率', '最终功率', 'Location', 'best');

% 5.2 用户SINR分布
figure('Position', [200, 200, 800, 600]);
hold on; grid on; box on;
bar(1:K, SINR_list, 'FaceColor', [0.6, 0.8, 1], 'EdgeColor', 'black');
plot(xlim, [gamma_dB, gamma_dB], 'r--', 'LineWidth', 2);
xlabel('用户索引', 'FontSize', 14);
ylabel('SINR (dB)', 'FontSize', 14);
title('基于IFGO算法优化后各用户SINR分布', 'FontSize', 16);
legend('用户SINR', sprintf('SINR阈值=%.1f dB', gamma_dB), 'Location', 'best');

fprintf('\n优化完成！\n');

% ===================== 6. 局部函数定义 =====================
% 6.1 修正的适应度函数
function fitness = fitnessFunction(x, G, Hrk, Hdk, K, N, M, sigma_k_squared, gamma_linear)
    % 解析优化变量
    theta = x(1:N);
    W_real = reshape(x(N+1:N+M*K), M, K);
    W_imag = reshape(x(N+M*K+1:end), M, K);
    W = W_real + 1i*W_imag;
    Theta = diag(exp(1i*theta));
    
    % 计算总功率与SINR约束
    total_power = sum(vecnorm(W, 2, 1).^2);
    sinr_violation = 0;
    constraint_violated = false;
    
    for k = 1:K
        h_eq = Hrk(k, :) * Theta * G + Hdk(k, :);
        signal = abs(h_eq * W(:, k))^2;
        interference = 0;
        for j = 1:K
            if j ~= k
                interference = interference + abs(h_eq * W(:, j))^2;
            end
        end
        sinr = signal / (interference + sigma_k_squared);
        if sinr < gamma_linear
            constraint_violated = true;
            sinr_violation = sinr_violation + (gamma_linear - sinr)^2; % 修正：使用平方惩罚
        end
    end
    
    % 修正的适应度赋值
    if constraint_violated
        fitness = 1e6 + 1e9 * sinr_violation; % 修正：基础惩罚 + 违反程度惩罚
    else
        fitness = total_power;
    end
end

% 6.2 种群适应度批量计算
function fitness_vec = fitness_pop(pop, G, Hrk, Hdk, K, N, M, sigma_k_squared, gamma_linear)
    pop_size = size(pop, 1);
    fitness_vec = zeros(pop_size, 1);
    for i = 1:pop_size
        fitness_vec(i) = fitnessFunction(pop(i, :), G, Hrk, Hdk, K, N, M, sigma_k_squared, gamma_linear);
    end
end

% 6.3 解向量解析
function [theta, W] = extract_solution(x, N, M, K)
    theta = x(1:N);
    W_real = reshape(x(N+1:N+M*K), M, K);
    W_imag = reshape(x(N+M*K+1:end), M, K);
    W = W_real + 1i*W_imag;
end

% 6.4 混沌初始化
function Positions = chaos_initialization(SearchAgents_no, dim, ub, lb)
    Boundary_no = size(ub, 2);
    Positions = zeros(SearchAgents_no, dim);
    mu = 4;
    
    if Boundary_no == 1
        for d = 1:dim
            x0 = 0.1 + 0.8 * mod((d * 0.05), 1);
            while abs(x0 - 0.25) < 0.01 || abs(x0 - 0.5) < 0.01 || abs(x0 - 0.75) < 0.01 || x0 <= 0 || x0 >= 1
                x0 = 0.1 + 0.8 * rand;
            end
            
            chaos_seq = zeros(SearchAgents_no, 1);
            x = x0;
            for i = 1:SearchAgents_no
                x = mu * x * (1 - x);
                chaos_seq(i) = x;
            end
            Positions(:, d) = lb + (ub - lb) * chaos_seq;
        end
    else
        for d = 1:dim
            x0 = 0.1 + 0.8 * mod((d * 0.05), 1);
            while abs(x0 - 0.25) < 0.01 || abs(x0 - 0.5) < 0.01 || abs(x0 - 0.75) < 0.01 || x0 <= 0 || x0 >= 1
                x0 = 0.1 + 0.8 * rand;
            end
            
            chaos_seq = zeros(SearchAgents_no, 1);
            x = x0;
            for i = 1:SearchAgents_no
                x = mu * x * (1 - x);
                chaos_seq(i) = x;
            end
            ub_i = ub(d);
            lb_i = lb(d);
            Positions(:, d) = lb_i + (ub_i - lb_i) * chaos_seq;
        end
    end
    
    enhance_ratio = 0.2;
    num_enhance = round(SearchAgents_no * enhance_ratio);
    enhance_indices = randperm(SearchAgents_no, num_enhance);
    
    for i = enhance_indices
        for d = 1:dim
            if rand < 0.5
                tent_val = rand;
                if tent_val < 0.5
                    tent_val = 2 * tent_val;
                else
                    tent_val = 2 * (1 - tent_val);
                end
                
                if Boundary_no == 1
                    Positions(i, d) = lb + (ub - lb) * tent_val;
                else
                    ub_i = ub(d);
                    lb_i = lb(d);
                    Positions(i, d) = lb_i + (ub_i - lb_i) * tent_val;
                end
            end
        end
    end
end

% 6.5 FGO算法
function [gbest, gbestval, fitcount, RecordT, power_history] = IFGO_func_power(fhd, D, ps, Max_nfe, Xmin, Xmax, M, K, N_irs, gamma_linear)
    N = ps;
    Max_iter = floor(Max_nfe / ps);
    dim = D;
    lb = Xmin;
    ub = Xmax;
    
    tic;
    Best_pos = zeros(1, dim);
    Best_score = inf;
    Sp = chaos_initialization(N, dim, ub, lb);
    S = Sp;
    fit = zeros(1, N);
    
    % 初始适应度计算
    for i = 1:N
        fit(i) = feval(fhd, S(i, :));
    end
    [Best_score, idx] = min(fit);
    Best_pos = S(idx, :);
    fitcount = N;
    
    % 修正的功率记录
    power_history = zeros(Max_iter, 1);
    best_power_so_far = inf; % 修正：初始化为无穷大
    
    fprintf('优化参数: 维度=%d, 种群=%d, 最大迭代=%d\n', dim, N, Max_iter);
    print_interval = max(1, round(Max_iter/10));
    
    % 主循环
    for t = 1:Max_iter
        Score = Best_score; % 修正：使用适应度值而非功率值
        
        % 1. 营养分配
        if t <= Max_iter/2
            nutrients = rand(N, 1);
        else
            nutrients = fit';
        end
        nutrients = nutrients / (sum(nutrients) + eps) + 2*rand;
        
        % 2. 种群更新
        if rand < rand
            for i = 1:N
                % 随机选择三个不同个体
                a = randi(N); b = randi(N); c = randi(N);
                while a==i || b==i || c==i || a==b || a==c || b==c
                    a = randi(N); b = randi(N); c = randi(N);
                end
                
                p = (fit(i)-min(fit)) / (max(fit)-min(fit)+eps);
                Er = 0.5+0.2*(1 - tanh(5*(t /Max_iter - 0.5)));
                if p < Er
                    F = (fit(i)/(sum(fit)+eps)) * rand * (1 - t/Max_iter);
                    E = exp(F);
                    r1 = rand(1, dim);
                    r2 = rand;
                    U1 = r1 < r2;
                    S(i, :) = U1.*S(i, :) + (1-U1).*(Best_pos + E.*(S(a, :) - S(b, :)));
                else
                    Ec = (rand(1, dim)-0.5).*rand.*(S(a, :)-S(b, :));
                    if rand < 0.5
                       De2 = rand(1, dim).*(S(i, :) - Best_pos).*(rand(1, dim)>rand); 
                       S(i,:) = S(i,:) +De2.*nutrients(i) + Ec*(rand>rand);
                    else
                       De = rand.*(S(a, :) - S(i, :)) + rand(1, dim).*((rand>2*rand-1).*Best_pos - S(i, :)).*(rand>0.9);
                       S(i, :) = S(i, :) + De.*nutrients(i)+ Ec*(rand>0.7);
                    end
                end
                
                % 边界裁剪
                S(i, :) = max(min(S(i, :), ub), lb);
                
                % 适应度评估与更新
                new_fit = feval(fhd, S(i, :));
                fitcount = fitcount + 1;
                
                if new_fit < fit(i)
                   Sp(i, :) = S(i, :);
                   fit(i) = new_fit;
                   if new_fit < Best_score
                        Best_score = new_fit;
                        Best_pos = S(i, :);
                   end
                else
                    S(i, :) = Sp(i, :);
                end
            end
        else
            r5 = rand;
            for i = 1:N
                indices = randperm(N);
                indices(indices == i) = [];
                a = indices(1);
                b = indices(2);
                c = indices(3);
                
                if rand < 0.5*(1-sqrt(t/Max_iter))
                    EL = 1 + exp(fit(i)/(sum(fit)+eps))*(rand>0.5);
                    Dep1 = S(b, :) - S(c, :);
                    Dep2 = S(a, :) - Best_pos;
                    r1 = rand(1, dim); r2 = rand;
                    U1 = r1 < r2;
                    S(i, :) = U1.*S(i, :) + (1-U1).*(S(i, :) + r5.*Dep1.*EL + (1-r5).*Dep2.*EL);
                else
                    sig = sign(rand - 0.5);
                    F = (fit(i)/(sum(fit)+eps)) * rand * (1 - t/Max_iter)^(1 - t/Max_iter);
                    E = exp(F);
                    for j = 1:dim
                        mu = sig * rand * E;
                        if rand > 0.5
                            S(i,j) = ((t/Max_iter)*Best_pos(j) + (1-t/Max_iter)*S(a,j) + S(b,j))/2 + mu*abs((S(c,j)+S(a,j)+S(b,j))/3 - S(i,j));
                        end
                    end
                end
                
                S(i, :) = max(min(S(i, :), ub), lb);
                
                new_fit = feval(fhd, S(i, :));
                fitcount = fitcount + 1;
                
                if new_fit < fit(i)
                   Sp(i, :) = S(i, :);
                   fit(i) = new_fit;
                   if new_fit < Best_score
                        Best_score = new_fit;
                        Best_pos = S(i, :);
                   end
                else
                    S(i, :) = Sp(i, :);
                end
            end
        end
        
        % 修正：停滞检测和交叉操作
        if abs(Score - Best_score) < 1000
            NEW_pos = S;
            
            % 横向交叉策略
            for i = 1:N
                if (mod(i,2) == 1) && i < N
                    for j = 1:dim
                        r = rand();
                        c = 2*rand()-1;
                        NEW_pos(i,j) = r*S(i,j) + (1-r)*S(i+1,j) + c*(S(i,j)-S(i+1,j));
                    end
                elseif (mod(i,2) == 0)
                    for j = 1:dim
                        r = rand();
                        c = 2*rand()-1;
                        NEW_pos(i,j) = r*S(i-1,j) + (1-r)*S(i,j) + c*(S(i-1,j)-S(i,j));
                    end
                end
                
                % 边界处理
                Flag4ub = NEW_pos(i,:) > ub;
                Flag4lb = NEW_pos(i,:) < lb;
                NEW_pos(i,:) = (NEW_pos(i,:).*(~(Flag4ub+Flag4lb))) + ub.*Flag4ub + lb.*Flag4lb;
                
                nF = feval(fhd, NEW_pos(i, :));
                fitcount = fitcount + 1;
                
                if nF < fit(i)
                   S(i, :) = NEW_pos(i, :);
                   Sp(i, :) = S(i, :);
                   fit(i) = nF;
                   if nF < Best_score
                      Best_pos = S(i, :);
                      Best_score = nF;
                   end
                else
                    S(i, :) = Sp(i, :);
                end 
            end
            
            % 纵向交叉策略
            for i = 1:N
                for j = 1:dim
                   d1 = randperm(dim,1);
                   d2 = randperm(dim,1);
                   r1 = rand();
                   NEW_pos(i,j) = r1*S(i,d1) + (1-r1)*S(i,d2);
                end
                
                Flag4ub = NEW_pos(i,:) > ub;
                Flag4lb = NEW_pos(i,:) < lb;
                NEW_pos(i,:) = (NEW_pos(i,:).*(~(Flag4ub+Flag4lb))) + ub.*Flag4ub + lb.*Flag4lb;
                
                nF = feval(fhd, NEW_pos(i, :));
                fitcount = fitcount + 1;
                
                if nF < fit(i)
                    S(i, :) = NEW_pos(i, :);
                    Sp(i, :) = S(i, :);
                    fit(i) = nF;
                    if nF < Best_score
                        Best_pos = S(i, :);
                        Best_score = nF;
                    end
                else
                    S(i, :) = Sp(i, :);
                end
            end
        end
        
        % 修正：记录当前最优解的功率值
        if Best_score < 1e6 % 只有可行解才记录功率
            [~, W_current] = extract_solution(Best_pos, N_irs, M, K);
            current_power = sum(vecnorm(W_current, 2, 1).^2);
            power_history(t) = current_power;
            if current_power < best_power_so_far
                best_power_so_far = current_power;
            end
        else
            % 不可行解，记录上一次的最优功率
            if t == 1
                power_history(t) = inf;
            else
                power_history(t) = power_history(t-1);
            end
        end
        
        % 进度打印
        if mod(t, print_interval) == 0 || t == Max_iter
            progress = round(t/Max_iter * 100);
            if power_history(t) < inf
                power_dBm = 10*log10(power_history(t)*1000);
                fprintf('\r进度: %d%% (迭代=%d/%d), 历史最优功率=%.2f dBm, 适应度=%.2e', ...
                        progress, t, Max_iter, power_dBm, Best_score);
            else
                fprintf('\r进度: %d%% (迭代=%d/%d), 无可行解, 适应度=%.2e', ...
                        progress, t, Max_iter, Best_score);
            end
        end
    end
    
    RecordT = toc;
    gbest = Best_pos;
    gbestval = Best_score;
    
    if power_history(1) < inf && power_history(end) < inf
        initial_power_dBm = 10*log10(power_history(1)*1000);
        final_power_dBm = 10*log10(power_history(end)*1000);
        optimization_gain = initial_power_dBm - final_power_dBm;
        fprintf('\n优化完成! 总耗时=%.2f秒, 功率优化幅度=%.2f dBm\n', RecordT, optimization_gain);
    else
        fprintf('\n优化完成! 总耗时=%.2f秒\n', RecordT);
    end
end


function W_best = pso_beam_adaptive(Aq, PdM, alpha, nParticles, maxIter)
% Đầu vào:
%   Aq         : steering matrix (M x K)
%   PdM        : desired pattern (1 x K)
%   alpha      : index các điểm dùng cho hàm cost
%   nParticles : số hạt
%   maxIter    : số vòng lặp
%
% Đầu ra:
%   W_best     : vector trọng số tốt nhất (M x 1, complex)

    %----------------- Kích thước bài toán --------------------
    [M, K] = size(Aq);
    D = M;                     % số chiều (1 pha cho mỗi anten)
    N = nParticles;

    phi_min = -pi;
    phi_max =  pi;

    %----------------- Khởi tạo tham số APSO ------------------
    c1 = 2.0;
    c2 = 2.0;
    delta = 0.05;              % bước Increase/Reduce
    sigma_els = 0.1;           % độ nhiễu ELS (cho pha)

    %----------------- Khởi tạo quần thể ----------------------
    pos = phi_min + (phi_max - phi_min) * rand(N, D);  % pha
    vel = zeros(N, D);

    pbest_pos = pos;
    pbest_fit = inf(N,1);

    for i = 1:N
        w_i = exp(1j * pos(i,:)).';               % M x 1
        pbest_fit(i) = cost_function(w_i, Aq, PdM, alpha);
    end

    % gBest ban đầu
    [gbest_fit, idx] = min(pbest_fit);
    gbest_pos = pbest_pos(idx,:);                % 1 x D

    %----------------- Vòng lặp APSO --------------------------
    for iter = 1:maxIter

        % ===== 1. TÍNH d_i, d_max, d_min, d_g =================
        di = zeros(N,1);
        for i = 1:N
            diff = pos - pos(i,:);               % N x D
            dist = sqrt(sum(diff.^2, 2));        % N x 1
            di(i) = mean(dist);
        end
        d_max = max(di);
        d_min = min(di);
        d_g   = di(idx);                         % idx: hạt gBest

        if d_max == d_min
            f = 0.5;                             % tránh chia 0
        else
            % ===== 2. EVOLUTIONARY FACTOR f ==================
            f = (d_g - d_min) / (d_max - d_min);
        end

        % ===== 3. ƯỚC LƯỢNG TRẠNG THÁI TIẾN HOÁ =============
        % chia 4 vùng đơn giản: Exploration, Exploitation,
        % Convergence, Jumping out
        if f < 0.25
            state = "Exploration";
        elseif f < 0.5
            state = "Exploitation";
        elseif f < 0.75
            state = "Convergence";
        else
            state = "Jumping";
        end

        % ===== 4. CẬP NHẬT c1, c2 (Increase / Reduce) ========
        switch state
            case "Convergence"
                c1 = c1 + delta;         % Increase c1
                c2 = c2 + delta;         % Increase c2
            case "Exploitation"
                c1 = c1 + delta;         % Increase c1
                c2 = c2 - delta;         % Reduce  c2
            case "Exploration"
                c1 = c1 + delta;         % Increase c1
                c2 = c2 - delta;         % Reduce  c2
            case "Jumping"
                c1 = c1 - delta;         % Reduce  c1
                c2 = c2 + delta;         % Increase c2
        end

        % Giới hạn c1, c2 trong [1.5, 2.5] như paper gợi ý
        c1 = min(max(c1, 1.5), 2.5);
        c2 = min(max(c2, 1.5), 2.5);

        % ===== 5. ELITIST LEARNING cho gBest =================
        % (nhiễu Gaussian lên gbest_pos)
        gbest_trial = gbest_pos + sigma_els * randn(1,D);
        gbest_trial = angle(exp(1j * gbest_trial));    % wrap [-pi,pi]

        w_trial = exp(1j * gbest_trial.').';
        w_trial_col = w_trial.';                      % M x 1
        fit_trial = cost_function(w_trial_col, Aq, PdM, alpha);

        if fit_trial < gbest_fit
            gbest_fit = fit_trial;
            gbest_pos = gbest_trial;
        end

        % ===== 6. ADAPTIVE INERTIA ω(f) ======================
        w_inertia = 1 / (1 + 1.5 * exp(-2.6 * f));

        % ===== 7. CẬP NHẬT PSO (v, x) =======================
        for i = 1:N
            r1 = rand(1,D);
            r2 = rand(1,D);

            vel(i,:) = w_inertia * vel(i,:) ...
                     + c1 * r1 .* (pbest_pos(i,:) - pos(i,:)) ...
                     + c2 * r2 .* (gbest_pos      - pos(i,:));

            pos(i,:) = pos(i,:) + vel(i,:);
            pos(i,:) = angle(exp(1j * pos(i,:)));      % wrap pha

            % Đánh giá lại hạt
            w_i = exp(1j * pos(i,:)).';
            fit_i = cost_function(w_i, Aq, PdM, alpha);

            % cập nhật pBest
            if fit_i < pbest_fit(i)
                pbest_fit(i) = fit_i;
                pbest_pos(i,:) = pos(i,:);
            end
        end

        % cập nhật gBest
        [gbest_fit, idx] = min(pbest_fit);
        gbest_pos = pbest_pos(idx,:);

        fprintf("Iter %3d | f=%.3f | w=%.3f | c1=%.3f | c2=%.3f | best=%.4f | state=%s\n", ...
                iter, f, w_inertia, c1, c2, gbest_fit, state);
    end

    %----------------- Kết quả cuối cùng ----------------------
    W_best = exp(1j * gbest_pos(:));   % vector cột M x 1
end

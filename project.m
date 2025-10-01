%% =======================================================================
%  Segway (Two-Wheeled Inverted Pendulum)
%  TS-Fuzzy Baseline + MPPI Trajectory Tracking (3D Animation)
%  [FINAL VERSION: S-Curve Path + Path Smoothing + All Tuning]
% ========================================================================
close all; clear; clc;
fprintf('=== T-S Fuzzy + MPPI Segway S-Curve Tracking (Final Tuned Version) ===\n\n');

%% 1) 물리 파라미터
g = 9.81;  L = 0.085; m_p = 2.0; m_w = 1.0; M_t = m_p + 2*m_w;
R_wheel = 0.065; I_p = 0.019; I_w = 0.002;

% '부드러운' 직립 제어를 위한 Pole 값 설정
P = [-0.6, -0.7, -0.8, -0.9];

[K1, K2, K3] = calculate_gains(M_t, R_wheel, L, m_p, I_p, I_w, g, P);
fprintf('TS-Fuzzy baseline gains ready.\n');

%% 2) MPPI 파라미터
mppi.horizon      = 15;
mppi.num_samples  = 300;
mppi.lambda       = 1.0;
mppi.noise_std_u1 = 1.8;
mppi.noise_std_u2 = 0.6;
mppi.u1_max       = 10;
mppi.u2_max       = 2.0;
Q_pos   = diag([550, 550]);
q_psi   = 3.8;
q_upright = 70;
R_cost  = diag([0.05, 0.02]);
q_v_pen = 35;%원래 40
q_vel   = 50;

%% 3) 시뮬레이션 설정
dt    = 0.02;
T_sim = 35.0;
steps = round(T_sim/dt);
[pathXY, pathPsi, pathV] = make_reference_path(T_sim, dt);

X0     = pathXY(1,1); Y0 = pathXY(1,2); psi0 = pathPsi(1);
s0     = 0; v0 = 0; theta0 = pi - 0.05; thetad0= 0;
x_current = [X0; Y0; psi0; s0; v0; theta0; thetad0];
goal = pathXY(end,:);

% 최종 튜닝된 PD 제어기 파라미터
pp.k_psi = 2.5;
pp.k_d   = 0.7;
pp.lookahead = 3;

%% 4) 3D 애니메이션 설정
figure('Name', 'Segway 3D Animation', 'units','normalized','outerposition',[0 0 1 1]);
ax = gca; hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
view(ax, 30, 20);
plot3(ax, pathXY(:,1), pathXY(:,2), zeros(size(pathXY,1),1), 'r--', 'LineWidth', 1.5, 'DisplayName', 'Reference Path');
plot3(ax, pathXY(1,1), pathXY(1,2), 0, 'go', 'MarkerSize',10, 'MarkerFaceColor','g');
plot3(ax, pathXY(end,1), pathXY(end,2), 0, 'rx', 'MarkerSize',12, 'LineWidth',2);
axis_margin = 2; xlim(ax, [min(pathXY(:,1))-axis_margin, max(pathXY(:,1))+axis_margin]); ylim(ax, [min(pathXY(:,2))-axis_margin, max(pathXY(:,2))+axis_margin]); zlim(ax, [-L, L*2]);
xlabel(ax, 'X (m)'); ylabel(ax, 'Y (m)'); zlabel(ax, 'Z (m)'); title(ax, 'Segway 3D Animation');
segway_handle = draw_segway(ax, x_current, L, R_wheel);
trace_handle = plot3(ax, x_current(1), x_current(2), R_wheel, 'b-', 'LineWidth', 2, 'DisplayName', 'Actual Trajectory');
legend(ax, 'show', 'Location', 'northeast');

%% 5) 시뮬레이션 루프
hist   = zeros(steps, numel(x_current));
u_hist = zeros(steps, 2);
fprintf('Simulation start... \n');
for k = 1:steps
    path_struct.XY = pathXY; path_struct.Psi = pathPsi; path_struct.V = pathV;
    u = mppi_ts_fuzzy_traj_controller( ...
        x_current, k, path_struct, ...
        K1, K2, K3, mppi, dt, ...
        g, L, m_p, M_t, R_wheel, I_p, I_w, ...
        Q_pos, q_psi, q_upright, R_cost, pp, q_v_pen, q_vel);
    x_next = segway_traj_model_rk4(x_current, u, dt, g, L, m_p, M_t, R_wheel, I_p, I_w);
    hist(k,:)   = x_current.' ; u_hist(k,:) = u.' ; x_current   = x_next;
    if mod(k, 5) == 0
        if isgraphics(trace_handle) && isvalid(trace_handle)
            update_segway(segway_handle, x_current, L, R_wheel);
            set(trace_handle, 'XData', hist(1:k,1), 'YData', hist(1:k,2), 'ZData', R_wheel * ones(k,1));
            drawnow limitrate;
        else
            fprintf('Animation window was closed. Stopping simulation.\n');
            break;
        end
    end
    if norm(x_current(1:2) - goal.') < 0.2
        fprintf('Goal reached at step %d (%.2f s)\n', k, k*dt);
        hist = hist(1:k,:); u_hist = u_hist(1:k,:);
        break;
    end
end
fprintf('Simulation finished.\n');

%% 6) 입력 및 속도 표시
figure('Name','Outputs');
subplot(3,1,1); plot((1:length(u_hist))*dt, u_hist(:,1)); grid on; ylabel('\tau (N\cdot m)'); title('Control Inputs & Velocity');
subplot(3,1,2); plot((1:length(u_hist))*dt, u_hist(:,2)); grid on; ylabel('\omega (rad/s)');
subplot(3,1,3); hold on; plot((1:length(hist))*dt, hist(:,5), 'b-', 'DisplayName', 'Actual Velocity'); plot((1:length(pathV))*dt, pathV, 'r--', 'DisplayName', 'Target Velocity'); hold off; grid on; ylabel('Velocity (m/s)'); xlabel('time (s)'); legend;
fprintf('Done.\n');

%% ======================= 함수 선언부 ========================

function handle = draw_segway(ax, x, L, R_wheel)
    X = x(1); Y = x(2); psi = x(3); theta = x(6);
    R_body = [cos(psi) -sin(psi) 0; sin(psi) cos(psi) 0; 0 0 1] * ...
             [cos(theta-pi) 0 sin(theta-pi); 0 1 0; -sin(theta-pi) 0 cos(theta-pi)];
    R_wheels = [cos(psi) -sin(psi) 0; sin(psi) cos(psi) 0; 0 0 1];
    body_local = [0 0; 0 0; 0 L];
    axle_width = 0.2;
    axle_local = [0 0; -axle_width/2 axle_width/2; 0 0];
    body_global = R_body * body_local + [X; Y; R_wheel];
    axle_global = R_wheels * axle_local + [X; Y; R_wheel];
    wheel_width = 0.02;
    [x_cyl, y_cyl, z_cyl] = cylinder(R_wheel, 30);
    z_cyl = z_cyl * wheel_width - wheel_width/2;
    wheel_local_x = x_cyl; wheel_local_y = z_cyl; wheel_local_z = y_cyl;
    wheel_L_local_verts = [wheel_local_x(:), wheel_local_y(:) - axle_width/2, wheel_local_z(:)];
    wheel_L_global = (R_wheels * wheel_L_local_verts')' + [X, Y, R_wheel];
    wheel_R_local_verts = [wheel_local_x(:), wheel_local_y(:) + axle_width/2, wheel_local_z(:)];
    wheel_R_global = (R_wheels * wheel_R_local_verts')' + [X, Y, R_wheel];
    hold(ax, 'on');
    handle.body = plot3(ax, body_global(1,:), body_global(2,:), body_global(3,:), 'k', 'LineWidth', 4);
    handle.axle = plot3(ax, axle_global(1,:), axle_global(2,:), axle_global(3,:), 'k', 'LineWidth', 3);
    handle.wheel_L = surf(ax, reshape(wheel_L_global(:,1),2,[]), reshape(wheel_L_global(:,2),2,[]), reshape(wheel_L_global(:,3),2,[]), 'FaceColor', '#4DBEEE', 'EdgeColor', 'none');
    handle.wheel_R = surf(ax, reshape(wheel_R_global(:,1),2,[]), reshape(wheel_R_global(:,2),2,[]), reshape(wheel_R_global(:,3),2,[]), 'FaceColor', '#4DBEEE', 'EdgeColor', 'none');
end

function update_segway(handle, x, L, R_wheel)
    X = x(1); Y = x(2); psi = x(3); theta = x(6);
    R_body = [cos(psi) -sin(psi) 0; sin(psi) cos(psi) 0; 0 0 1] * ...
             [cos(theta-pi) 0 sin(theta-pi); 0 1 0; -sin(theta-pi) 0 cos(theta-pi)];
    R_wheels = [cos(psi) -sin(psi) 0; sin(psi) cos(psi) 0; 0 0 1];
    axle_width = 0.2; wheel_width = 0.02;
    body_local = [0 0; 0 0; 0 L];
    axle_local = [0 0; -axle_width/2 axle_width/2; 0 0];
    body_global = R_body * body_local + [X; Y; R_wheel];
    axle_global = R_wheels * axle_local + [X; Y; R_wheel];
    set(handle.body, 'XData', body_global(1,:), 'YData', body_global(2,:), 'ZData', body_global(3,:));
    set(handle.axle, 'XData', axle_global(1,:), 'YData', axle_global(2,:), 'ZData', axle_global(3,:));
    [x_cyl, y_cyl, z_cyl] = cylinder(R_wheel, 30);
    z_cyl = z_cyl * wheel_width - wheel_width/2;
    wheel_local_x = x_cyl; wheel_local_y = z_cyl; wheel_local_z = y_cyl;
    wheel_L_local_verts = [wheel_local_x(:), wheel_local_y(:) - axle_width/2, wheel_local_z(:)];
    wheel_L_global = (R_wheels * wheel_L_local_verts')' + [X, Y, R_wheel];
    wheel_R_local_verts = [wheel_local_x(:), wheel_local_y(:) + axle_width/2, wheel_local_z(:)];
    wheel_R_global = (R_wheels * wheel_R_local_verts')' + [X, Y, R_wheel];
    set(handle.wheel_L, 'XData', reshape(wheel_L_global(:,1),2,[]), 'YData', reshape(wheel_L_global(:,2),2,[]), 'ZData', reshape(wheel_L_global(:,3),2,[]));
    set(handle.wheel_R, 'XData', reshape(wheel_R_global(:,1),2,[]), 'YData', reshape(wheel_R_global(:,2),2,[]), 'ZData', reshape(wheel_R_global(:,3),2,[]));
end

function [pathXY, pathPsi, pathV] = make_reference_path(Tsim, dt)
    t = (0:dt:Tsim).';
    num_points = numel(t);

    % S-Curve 파라미터
    total_dist = 14; 
    amplitude = 2.5;
    
    % 경로 생성
    x = linspace(0, total_dist, num_points);
    y = amplitude * sin((2*pi / total_dist) * x);
    
    xp = gradient(x,dt); yp = gradient(y,dt);
    psi_raw = atan2(yp,xp);
    
    % 경로 다듬기 (Path Smoothing)
    window_size = 11;
    psi_smooth = movmean(unwrap(psi_raw), window_size);
    psi_smooth = wrapToPi(psi_smooth);
    
    pathXY = [x(:), y(:)];
    pathPsi = psi_smooth(:);

    % 안정적인 속도 프로파일 생성
    max_v = 1.0;
    turn_v = 0.5;
    
    d_psi = abs(gradient(unwrap(pathPsi), dt));
    norm_d_psi = (d_psi - min(d_psi)) / (max(d_psi) - min(d_psi) + eps);
    pathV = max_v - (max_v - turn_v) * norm_d_psi.^0.8;
    
    % 부드러운 출발 및 정지
    ramp_len = round(length(pathV) * 0.15);
    pathV(1:ramp_len) = pathV(1:ramp_len) .* linspace(0, 1, ramp_len).';
    pathV(end-ramp_len+1:end) = pathV(end-ramp_len+1:end) .* linspace(1, 0, ramp_len).';
end

function u_opt = mppi_ts_fuzzy_traj_controller(x, k, path, ...
        K1, K2, K3, mppi, dt, g, L, m_p, M_t, R, I_p, I_w, ...
        Q_pos, q_psi, q_upright, R_cost, pp, q_v_pen, q_vel)

    persistent last_epsi;
    if isempty(last_epsi), last_epsi = 0; end

    psi = x(3);
    x4 = [x(4); x(5); x(6); x(7)];
    tau_nom = ts_fuzzy_baseline_controller(x4, [0; 0; pi; 0], K1, K2, K3);

    lookahead_idx = min(k + pp.lookahead, size(path.XY, 1));
    ref_psi_lookahead = path.Psi(lookahead_idx);

    epsi = wrapToPi(ref_psi_lookahead - psi);
    d_epsi = (epsi - last_epsi) / dt;
    omega_nom = pp.k_psi * epsi + pp.k_d * d_epsi;
    last_epsi = epsi;

    u_nom = [tau_nom; omega_nom];

    U_noise_tau = mppi.noise_std_u1 * (2*rand(mppi.num_samples, mppi.horizon)-1);
    U_noise_omg = mppi.noise_std_u2 * (2*rand(mppi.num_samples, mppi.horizon)-1);
    costs = zeros(mppi.num_samples, 1);
    path_len = size(path.XY, 1);
    for kk = 1:mppi.num_samples
        x_k = x; cost_k = 0;
        for h = 1:mppi.horizon
            u_kh = [u_nom(1)+U_noise_tau(kk,h); u_nom(2)+U_noise_omg(kk,h)];
            u_kh(1) = max(min(u_kh(1), mppi.u1_max), -mppi.u1_max);
            u_kh(2) = max(min(u_kh(2), mppi.u2_max), -mppi.u2_max);
            x_k = segway_traj_model_rk4(x_k, u_kh, dt, g, L, m_p, M_t, R, I_p, I_w);
            
            ref_idx = min(k + h, path_len);
            future_ref_xy = path.XY(ref_idx,:).';
            future_ref_psi = path.Psi(ref_idx);
            future_ref_v = path.V(ref_idx);
            
            pos_err = x_k(1:2) - future_ref_xy;
            epsi_h = wrapToPi(future_ref_psi - x_k(3));
            e_upright = wrapToPi(x_k(6) - pi);
            v_k = x_k(5);
            vel_err = v_k - future_ref_v;
            turn_penalty = q_v_pen * abs(epsi_h) * v_k^2;
            cost_k = cost_k + pos_err.'*Q_pos*pos_err + q_psi*(epsi_h^2) + q_upright*(e_upright^2) + q_vel*(vel_err^2) + u_kh.'*R_cost*u_kh + turn_penalty;
        end
        costs(kk) = cost_k;
    end
    beta = min(costs); w = exp(-(costs - beta)/mppi.lambda);
    w = w / (sum(w) + eps);
    du1 = sum(w .* U_noise_tau(:,1)); du2 = sum(w .* U_noise_omg(:,1));
    u_opt = u_nom + [du1; du2];
    u_opt(1) = max(min(u_opt(1), mppi.u1_max), -mppi.u1_max);
    u_opt(2) = max(min(u_opt(2), mppi.u2_max), -mppi.u2_max);
end

function u_ts = ts_fuzzy_baseline_controller(x4, x4_ref, K1, K2, K3)
    [h1,h2,h3] = membership_functions_3_rules(x4(3));
    err = x4 - x4_ref; err(3) = wrapToPi(err(3));
    u1 = -K1 * err; u2 = -K2 * err; u3 = -K3 * err;
    u_ts = h1*u1 + h2*u2 + h3*u3; u_ts = u_ts(1);
end

function [K1,K2,K3] = calculate_gains(M_t,R_wheel,L,m_p,I_p,I_w,g,P)
    theta = [pi, pi-pi/4, pi+pi/4]; K=cell(3,1);
    for i=1:3
        th=theta(i);
        M11=M_t*R_wheel^2+2*I_w; M12=M_t*R_wheel*L*cos(th);
        M22=m_p*L^2+I_p; Minv=1/(M11*M22-M12^2);
        A=[0 1 0 0;0 0 -M12*m_p*g*L*Minv 0;0 0 0 1;0 0 M11*m_p*g*L*Minv 0];
        B=[0; M22*R_wheel*Minv; 0; -M12*R_wheel*Minv];
        K{i}=place(A,B,P);
    end
    K1=K{1};K2=K{2};K3=K{3};
end

function [h1,h2,h3] = membership_functions_3_rules(theta)
    theta_error=wrapToPi(theta-pi); p=[-pi/2,0,pi/2]; w=zeros(1,3);
    w(1)=max(0,-theta_error*(theta_error<0)/(pi/2));
    w(2)=1-abs(theta_error)/(pi/2);
    w(3)=max(0,theta_error*(theta_error>0)/(pi/2));
    w=max(0,w); total_w=sum(w);
    if total_w>0,h=w/total_w;else,[~,idx]=min(abs(theta_error-p));h=zeros(1,3);h(idx)=1;end
    h1=h(2);h2=h(3);h3=h(1);
end

function dz = dynamics_forward(z,tau,g,L,m_p,M_t,R,I_p,I_w)
    theta=z(3);theta_dot=z(4);
    M11=M_t*R^2+2*I_w;M12=M_t*R*L*cos(theta);M22=m_p*L^2+I_p;M21=M12;
    f1=tau+M_t*R*L*sin(theta)*theta_dot^2;f2=m_p*g*L*sin(theta);
    M=[M11,M12;M21,M22];f=[f1;f2];
    if rcond(M)<eps,acc=[0;0];else acc=M\f;end
    v_dot=acc(1);theta_ddot=acc(2);
    dz=[z(2);v_dot;z(4);theta_ddot];
end

function xdot=traj_dynamics(x,u,g,L,m_p,M_t,R,I_p,I_w)
    tau=u(1);omega=u(2);
    z=[x(4);x(5);x(6);x(7)];
    dz=dynamics_forward(z,tau,g,L,m_p,M_t,R,I_p,I_w);
    v=x(5);psi=x(3);
    X_dot=v*cos(psi);Y_dot=v*sin(psi);psi_dot=omega;
    xdot=[X_dot;Y_dot;psi_dot;dz(1);dz(2);dz(3);dz(4)];
end

function x_next=segway_traj_model_rk4(x,u,dt,g,L,m_p,M_t,R,I_p,I_w)
    k1=traj_dynamics(x,u,g,L,m_p,M_t,R,I_p,I_w);
    k2=traj_dynamics(x+0.5*dt*k1,u,g,L,m_p,M_t,R,I_p,I_w);
    k3=traj_dynamics(x+0.5*dt*k2,u,g,L,m_p,M_t,R,I_p,I_w);
    k4=traj_dynamics(x+dt*k3,u,g,L,m_p,M_t,R,I_p,I_w);
    x_next=x+(dt/6)*(k1+2*k2+2*k3+k4);
end

function angle=wrapToPi(angle)
    angle=mod(angle+pi,2*pi)-pi;
end
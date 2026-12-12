% Figure 6C
% Initial condition (Saddle A for Fig 6C1, Saddle B for Figure 6C3)
clear; clc; close all;

% Toggle switch with self-activation
alpha = 1.2;    % uM/h
K = 0.5;        % uM
m = 4;          % dimensionless
delta = 1;      % /h

% Adaptive controller
zeta = 1;       % uM/h
theta = 1;      % uM/h
k = 1;          % /h
beta = 0;       % /h
beta_prime = 0; % /h
gamma = 100;    % /uM/h

% Nullclines
y1_lim = linspace(0, 3, 500);
y2_lim = linspace(0, 3, 500);
[Y1, Y2] = meshgrid(y1_lim, y2_lim);

p1 = (K^m)./(Y2.^m + K^m);
p2 = (K^m)./(Y1.^m + K^m);
p3 = (Y1.^m)./(Y1.^m + K^m);
p4 = (Y2.^m)./(Y2.^m + K^m);
p5 = Y1./(Y1 + K);
p6 = Y2./(Y2 + K);

A = gamma;
B = delta + gamma*(zeta/delta - (k*theta)/(delta^2))*p2;
C = -(k*theta/delta)*p2;
u1 = (-B + sqrt(B.^2 - 4*A.*C))./(2*A);

A_prime = gamma;
B_prime = delta + gamma*(zeta/delta - (k*theta)/(delta^2))*p1;
C_prime = -(k*theta/delta)*p1;
u1_prime = (-B_prime + sqrt(B_prime.^2 - 4*A_prime.*C_prime))./(2*A_prime);

dy1dt = alpha*p1 + alpha*p3 - delta*Y1 + beta*u1;
dy2dt = alpha*p2 + alpha*p4 - delta*Y2 - beta_prime*u1_prime.*p6;

% Find equilibrium points
y2_pts = linspace(0.25, 2, 5000);
p2_y2 = (K^m)./(y2_pts.^m + K^m);
p4_y2 = (y2_pts.^m)./(y2_pts.^m + K^m);
p5_y2 = y2_pts./(y2_pts + K);

% u1' QSSA
B2_pts = delta + gamma*(zeta/delta - (k*theta)/(delta^2))*p2_y2;
C2_pts = -(k*theta/delta)*p2_y2;
u1p_pts = (-B2_pts + sqrt(B2_pts.^2 - 4*gamma*C2_pts))./(2*gamma);

f = (delta*y2_pts + beta_prime*u1p_pts.*p5_y2 - alpha*p4_y2)./alpha;
y1_pts = nan(size(y2_pts));
valid  = (f > 0) & (f < 1);
y1_pts(valid) = K*((1 - f(valid))./f(valid)).^(1/m);

% u1 QSSA
p2_y1 = (K^m)./(y1_pts.^m + K^m);
p3_y1 = (y1_pts.^m)./(y1_pts.^m + K^m);
B1_pts = delta + gamma*(zeta/delta - (k*theta)/(delta^2))*p2_y1;
C1_pts = -(k*theta/delta)*p2_y1;
u1_pts = (-B1_pts + sqrt(B1_pts.^2 - 4*gamma*C1_pts))./(2*gamma);

dy1dt_pts = alpha*p2_y2 + alpha*p3_y1 - delta*y1_pts + beta*u1_pts;
i = find(dy1dt_pts(1:end-1).*dy1dt_pts(2:end) <= 0);

C1 = contourc(y1_lim, y2_lim, dy1dt, [0 0]);
C2 = contourc(y1_lim, y2_lim, dy2dt, [0 0]);
y1_max = max(C1(1,:));
y2_max = max(C1(1,:));

high_y1_eqm = [y1_max, 0];
saddle_A = [y1_pts(i(1)), y2_pts(i(1))];
int_eqm = [y1_pts(i(2)), y2_pts(i(2))];
saddle_B = [y1_pts(i(3)), y2_pts(i(3))];
high_y2_eqm = [0, y2_max];

% Stochastic Gillespie algorithm
n = 1000;                      % Number of stochastic cells
t_max = 20;                    % Simulation duration (hours)
dt = 0.25;                     % Time step
init_conc = saddle_B;          % Initial condition
Omega = 50;                    % system volume (molecules per uM)
beta = 5;                      % Activate controller 1
beta_prime = 5;                % Activate controller 2
line_alpha = 0.08;             % Transparency of trajectory lines

% Stoichiometry matrix
S = [
       1,  1, -1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0;  % Y1
       0,  0,  0,  0,  1,  1, -1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0;  % Y2
       0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0;  % X
       0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0, -1,  0,  0,  0,  0,  0,  0,  0;  % U1
       0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1, -1,  0,  0,  0,  0,  0,  0,  0;  % U2
       0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0;  % X'
       0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0, -1;  % U1'
       0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1, -1   % U2'
];

alpha_m = alpha*Omega;
K_m = K*Omega;
zeta_m = zeta*Omega;
theta_m = theta*Omega;
gamma_m = gamma/Omega;

high_y1_pts = [];
int_pts = [];
high_y2_pts = [];
histogram_y = zeros(n, 1);

figure(1);
hold on;

for i = 1:n
    state = round([init_conc(1)*Omega; init_conc(2)*Omega; 0; 0; 0; 0; 0; 0]);
    t = 0;
    next_t = dt;
    
    traj_y1 = state(1)/Omega;
    traj_y2 = state(2)/Omega;
    
    while t < t_max
        y1 = state(1); y2 = state(2); x = state(3); u1_m = state(4); u2_m = state(5);
        xp_m = state(6); u1p_m = state(7); u2p_m = state(8);
        
        rates = zeros(22, 1);
        rates(1) = alpha_m * (K_m^m / (y2^m + K_m^m)); % Y1 production
        rates(2) = alpha_m * (y1^m / (y1^m + K_m^m));  % Y1 positive feedback
        rates(3) = delta * y1;                         % Y1 decay
        rates(4) = beta * u1_m;                        % Y1 activation
        rates(5) = alpha_m * (K_m^m / (y1^m + K_m^m)); % Y2 production
        rates(6) = alpha_m * (y2^m / (y2^m + K_m^m));  % Y2 positive feedback
        rates(7) = delta * y2;                         % Y2 decay
        rates(8) = beta_prime * u1p_m * (y2 / (y2 + K_m));    % Y2 inhibition
        rates(9) = theta_m * (K_m^m / (y1^m + K_m^m)); % X prodction
        rates(10) = delta * x;                         % X decay
        rates(11) = k * x;                             % U1 production
        rates(12) = delta * u1_m;                      % U1 decay
        rates(13) = zeta_m * (K_m^m / (y1^m + K_m^m)); % U2 production
        rates(14) = delta * u2_m;                      % U2 decay
        rates(15) = gamma_m * u1_m * u2_m;             % U1/U2 sequestration
        rates(16) = theta_m * (K_m^m / (y2^m + K_m^m));% X' prodction
        rates(17) = delta * xp_m;                      % X' decay
        rates(18) = k * xp_m;                          % U1' production
        rates(19) = delta * u1p_m;                     % U1' decay
        rates(20) = zeta_m * (K_m^m / (y2^m + K_m^m)); % U2' production
        rates(21) = delta * u2p_m;                     % U2' decay
        rates(22) = gamma_m * u1p_m * u2p_m;           % U1'/U2' sequestration

        rate_sum = sum(rates);
        if rate_sum == 0
            break;
        end
        
        t = t - log(rand(1))/rate_sum;
        rxn_idx = find(cumsum(rates) >= rand(1) * rate_sum, 1, 'first'); % Selects reaction
        state = state + S(:, rxn_idx);
        
        if t >= next_t
            traj_y1(end+1) = state(1)/Omega;
            traj_y2(end+1) = state(2)/Omega;
            next_t = next_t + dt;
        end
    end
    
    final_y1 = state(1)/Omega;
    final_y2 = state(2)/Omega;
    histogram_y(i) = final_y1 - final_y2; % Store values for the histogram
    
    traj_y1(end+1) = final_y1;
    traj_y2(end+1) = final_y2;
    final_traj = [final_y1, final_y2];
    distance = [norm(high_y1_eqm - final_traj), norm(int_eqm - final_traj), norm(high_y2_eqm - final_traj)];
    [~, eqm] = min(distance);
    
    if eqm == 1
        high_y1_pts(end+1, :) = final_traj;
        plot(traj_y1, traj_y2, 'Color', [1, 0, 0, line_alpha], 'LineWidth', 1.0);
    elseif eqm == 2
        int_pts(end+1, :) = final_traj;
        plot(traj_y1, traj_y2, 'Color', [0, 0.7, 0, line_alpha], 'LineWidth', 1.0);
    else
        high_y2_pts(end+1, :) = [final_y1, final_y2];
        plot(traj_y1, traj_y2, 'Color', [0, 0, 1, line_alpha], 'LineWidth', 1.0);
    end
end

h_high_y1 = scatter(nan, nan, 25, 'r', 'filled');
h_int = scatter(nan, nan, 25, 'g', 'filled');
h_high_y2 = scatter(nan, nan, 25, 'b', 'filled');

if ~isempty(high_y1_pts)
    h_high_y1 = scatter(high_y1_pts(:,1), high_y1_pts(:,2), 25, 'r', 'filled');
end
if ~isempty(int_pts)
    h_int = scatter(int_pts(:,1), int_pts(:,2), 25, 'g', 'filled');
end
if ~isempty(high_y2_pts)
    h_high_y2 = scatter(high_y2_pts(:,1), high_y2_pts(:,2), 25, 'b', 'filled');
end

h_start = plot(init_conc(1), init_conc(2), 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 8);

contour(Y1, Y2, dy1dt, [0 0], 'LineWidth', 1.8, 'LineColor', 'k', 'LineStyle', '--');
contour(Y1, Y2, dy2dt, [0 0], 'LineWidth', 1.8, 'LineColor', 'k', 'LineStyle', '--');

xlabel('y_{1} (\muM)');
ylabel('y_{2} (\muM)');
%title('Phase Plane for Toggle Switch with Self-Activation');
xlim([0 3]);
ylim([0 3]);
axis square;
legend([h_high_y1, h_int, h_high_y2, h_start], {sprintf('High Y_{1} Equilibrium: %d cells', size(high_y1_pts, 1)), ...
    sprintf('Intermediate Equilibrium: %d cells', size(int_pts, 1)), sprintf('High Y_{2} Equilibrium: %d cells', size(high_y2_pts, 1)), ...
    sprintf('Saddle %c', 'A' + isequal(init_conc, saddle_B))});
grid on;
hold off;

% Probability distribution histogram
if isequal(init_conc, saddle_A)
    s = 1;
    x_label = 'y_{1} - y_{2}';
    x_lim = [-50 150];
else
    s = -1;
    x_label = 'y_{2} - y_{1}';
    x_lim = [-150 50];
end

figure(2);
hold on;
bin_edges = linspace(-150, 150, 151); % 150 bins

if ~isempty(high_y1_pts)
    diff_y1 = s*(high_y1_pts(:,1) - high_y1_pts(:,2))*Omega;
    histogram('BinEdges', bin_edges, 'BinCounts', histcounts(diff_y1, bin_edges)/n, 'FaceColor', 'r');
end
if ~isempty(int_pts)
    diff_int = s*(int_pts(:,1) - int_pts(:,2))*Omega;
    histogram('BinEdges', bin_edges, 'BinCounts', histcounts(diff_int, bin_edges)/n, 'FaceColor', 'g');
end
if ~isempty(high_y2_pts)
    diff_y2 = s*(high_y2_pts(:,1) - high_y2_pts(:,2))*Omega;
    histogram('BinEdges', bin_edges, 'BinCounts', histcounts(diff_y2, bin_edges)/n, 'FaceColor', 'b');
end

xlabel(x_label);
ylabel('Probability');
%title(sprintf('Probability Distribution of Y_{1} - Y_{2} (\\beta = %.1f, N = %d cells)', beta, n));
xlim(x_lim);
ylim([0 0.07]);
axis square;
grid on;
hold off;
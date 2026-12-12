% Figure 5A-B3
clear; clc; close all;

% Mutual activation motif
alpha = 2.2;    % uM/h
K = 1;          % uM
m = 3;          % dimensionless
delta = 1;      % /h

% Adaptive controller
zeta = 1;       % uM/h
theta = 1;      % uM/h
k = 1;          % /h
beta = 5;       % /h (OFF: beta = 0, ON: beta = 5)
gamma = 100;    % /uM/h

% Nullclines
y1_lim = linspace(0, 3, 500);
y2_lim = linspace(0, 3, 500);
[Y1, Y2] = meshgrid(y1_lim, y2_lim);

p3 = (Y1.^m)./(Y1.^m + K^m);
p4 = (Y2.^m)./(Y2.^m + K^m);
p5 = Y1./(Y1 + K);

A = gamma;
B = delta + gamma*(zeta/delta - (k*theta)/(delta^2)).*p3;
C = -(k*theta/delta)*p3;
u1 = (-B + sqrt(B.^2 - 4*A.*C))./(2*A);

dy1dt = alpha*p4 - delta*Y1 - beta*u1.*p5;
dy2dt = alpha*p3 - delta*Y2;

% Find saddle point
y1_pts = linspace(0.1, 1.9, 2000);
p3_pts = (y1_pts.^m)./(y1_pts.^m + K^m);
p5_pts = y1_pts./(y1_pts + K);
y2_pts = (alpha/delta)*p3_pts;
p4_pts = (y2_pts.^m)./(y2_pts.^m + K^m);
B_pts  = delta + gamma*(zeta/delta - (k*theta)/(delta^2)).*p3_pts;
C_pts  = -(k*theta/delta)*p3_pts;
u1_pts = (-B_pts + sqrt(B_pts.^2 - 4*gamma*C_pts))./(2*gamma);

dy1dt_pts = alpha*p4_pts - delta*y1_pts - beta*u1_pts.*p5_pts;
i = find(dy1dt_pts(1:end-1) <= 0 & dy1dt_pts(2:end) > 0, 1, 'first');

saddle_point = [y1_pts(i), y2_pts(i)];

% Stochastic Gillespie algorithm
n = 1000;                      % Number of stochastic cells
t_max = 20;                    % Simulation duration (hours)
dt = 0.25;                     % Time step
init_conc = saddle_point;      % Unstable saddle point
Omega = 50;                    % system volume (molecules per uM)
line_alpha = 0.08;             % Transparency of trajectory lines

% Stoichiometry matrix
S = [
     1, -1, -1,  0,  0,  0,  0,  0,  0,  0,  0,  0;  % Y1
     0,  0,  0,  1, -1,  0,  0,  0,  0,  0,  0,  0;  % Y2
     0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  0;  % X
     0,  0,  0,  0,  0,  0,  0,  1, -1,  0,  0, -1;  % U1
     0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -1, -1   % U2
];

alpha_m = alpha*Omega;
K_m = K*Omega;
zeta_m = zeta*Omega;
theta_m = theta*Omega;
gamma_m = gamma/Omega;

low_pts = [];
high_pts = [];
histogram_y1 = zeros(n, 1);

figure(1);
hold on;

for i = 1:n
    state = round([init_conc(1)*Omega; init_conc(2)*Omega; 0; 0; 0]);
    t = 0;
    next_t = dt;
    
    traj_y1 = state(1)/Omega;
    traj_y2 = state(2)/Omega;
    
    while t < t_max
        y1 = state(1); y2 = state(2); x = state(3); u1_m = state(4); u2_m = state(5);
        
        rates = zeros(12, 1);
        rates(1) = alpha_m * (y2^m / (y2^m + K_m^m));  % Y1 production
        rates(2) = delta * y1;                         % Y1 decay
        rates(3) = beta * u1_m * (y1 / (y1 + K_m));    % Y1 inhibition
        rates(4) = alpha_m * (y1^m / (y1^m + K_m^m));  % Y2 production
        rates(5) = delta * y2;                         % Y2 decay
        rates(6) = theta_m * (y1^m / (y1^m + K_m^m));  % X prodction
        rates(7) = delta * x;                          % X decay
        rates(8) = k * x;                              % U1 production
        rates(9) = delta * u1_m;                       % U1 decay
        rates(10) = zeta_m * (y1^m / (y1^m + K_m^m));  % U2 production
        rates(11) = delta * u2_m;                      % U2 decay
        rates(12) = gamma_m * u1_m * u2_m;             % U1/U2 sequestration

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
    histogram_y1(i) = final_y1; % Store values for the histogram
    
    traj_y1(end+1) = final_y1;
    traj_y2(end+1) = final_y2;
    
    if (final_y1 + final_y2) < sum(init_conc)
        low_pts(end+1, :) = [final_y1, final_y2];
        plot(traj_y1, traj_y2, 'Color', [1, 0, 0, line_alpha], 'LineWidth', 1.0);
    else
        high_pts(end+1, :) = [final_y1, final_y2];
        plot(traj_y1, traj_y2, 'Color', [0, 0, 1, line_alpha], 'LineWidth', 1.0);
    end
end

h_low = scatter(nan, nan, 25, 'r', 'filled');
h_high = scatter(nan, nan, 25, 'b', 'filled');

if ~isempty(low_pts)
    h_low = scatter(low_pts(:,1), low_pts(:,2), 25, 'r', 'filled');
end
if ~isempty(high_pts)
    h_high = scatter(high_pts(:,1), high_pts(:,2), 25, 'b', 'filled');
end

h_start = plot(init_conc(1), init_conc(2), 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 8);

contour(Y1, Y2, dy1dt, [0 0], 'LineWidth', 1.8, 'LineColor', 'k', 'LineStyle', '--');
contour(Y1, Y2, dy2dt, [0 0], 'LineWidth', 1.8, 'LineColor', 'k', 'LineStyle', '--');

xlabel('y_{1} (\muM)');
ylabel('y_{2} (\muM)');
%title('Phase Plane for Mutual Activation Motif');
xlim([0 3]);
ylim([0 3]);
axis square;
legend([h_low, h_high, h_start], {sprintf('Low State: %d cells', size(low_pts, 1)), sprintf('High State: %d cells', size(high_pts, 1)), 'Saddle Point'});
grid on;
hold off;

% Probability distribution histogram of y1
figure(2);
hold on;
bin_edges = linspace(0, 150, 151); % 150 bins

if ~isempty(low_pts)
    histogram('BinEdges', bin_edges, 'BinCounts', histcounts(low_pts(:,1)*Omega, bin_edges)/n, 'FaceColor', 'r');
end
if ~isempty(high_pts)
    histogram('BinEdges', bin_edges, 'BinCounts', histcounts(high_pts(:,1)*Omega, bin_edges)/n, 'FaceColor', 'b');
end

xlabel('y_{1}');
ylabel('Probability');
%title(sprintf('Probability Distribution of Y_{1} (\\beta = %.1f, N = %d cells)', beta, n));
xlim([-0.25 150]);
ylim([0 0.025]);
axis square;
grid on;
hold off;
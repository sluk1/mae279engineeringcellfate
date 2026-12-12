% Figure 6 nullclines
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
beta = 5;       % /h (OFF: beta = 0, ON: beta = 5)
beta_prime = 5; % /h (OFF: beta = 0, ON: beta = 5)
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
B = delta + gamma*(zeta/delta - (k*theta)/(delta^2)).*p2;
C = -(k*theta/delta)*p2;
u1 = (-B + sqrt(B.^2 - 4*A.*C))./(2*A);

A_prime = gamma;
B_prime = delta + gamma*(zeta/delta - (k*theta)/(delta^2)).*p1;
C_prime = -(k*theta/delta)*p1;
u1_prime = (-B_prime + sqrt(B_prime.^2 - 4*A_prime.*C_prime))./(2*A_prime);

dy1dt = alpha*p1 + alpha*p3 - delta*Y1 + beta*u1;
dy2dt = alpha*p2 + alpha*p4 - delta*Y2 - beta_prime*u1_prime.*p6;

% Find equilibrium points
y2_pts = linspace(0.1, 2, 5000);
p2_y2 = (K^m)./(y2_pts.^m + K^m);
p4_y2 = (y2_pts.^m)./(y2_pts.^m + K^m);
p5_y2 = y2_pts./(y2_pts + K);

% u1' QSSA
B2_pts = delta + gamma*(zeta/delta - (k*theta)/(delta^2))*p2_y2;
C2_pts = -(k*theta/delta)*p2_y2;
u1p_pts = (-B2_pts + sqrt(B2_pts.^2 - 4*gamma*C2_pts))./(2*gamma);

% Solve dy2/dt = 0 for y1_pts
f = (delta*y2_pts + beta_prime*u1p_pts.*p5_y2 - alpha*p4_y2)./alpha;
y1_pts = nan(size(y2_pts));
valid  = (f > 0) & (f < 1);
y1_pts(valid) = K*((1 - f(valid))./f(valid)).^(1/m);

% u1 QSSA
p2_y1 = (K^m)./(y1_pts.^m + K^m);
p3_y1 = (y1_pts.^m)./(y1_pts.^m + K^m);
p5_y1 = y1_pts./(y1_pts + K);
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
%saddle_B = [y1_pts(i(3)), y2_pts(i(3))];
high_y2_eqm = [0, y2_max];

figure(1);
hold on;

contour(Y1, Y2, dy1dt, [0 0], 'LineWidth', 1.8, 'LineColor', 'k', 'LineStyle', '--');
contour(Y1, Y2, dy2dt, [0 0], 'LineWidth', 1.8, 'LineColor', 'k', 'LineStyle', '--');

% Plotting all equilibrium points
%plot(high_y2_eqm(1), high_y2_eqm(2), 'ko', 'MarkerFaceColor', 'r');
%plot(saddle_B(1), saddle_B(2), 'ko', 'MarkerFaceColor', 'y');
%plot(int_eqm(1), int_eqm(2), 'ko', 'MarkerFaceColor', 'g');
%plot(saddle_A(1), saddle_A(2), 'ko', 'MarkerFaceColor', 'b');
%plot(high_y1_eqm(1), high_y1_eqm(2), 'ko', 'MarkerFaceColor', 'k');

xlabel('y_{1} (\muM)');
ylabel('y_{2} (\muM)');
%title('Phase Plane for Mutual Activation Motif');
xlim([0 3]);
ylim([0 3]);
axis square;
grid on;
hold off;
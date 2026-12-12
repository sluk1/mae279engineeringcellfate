% Figure 5B5
clear; clc; close all;

% Mutual activation motif
alpha = 2.2;    % uM/h
K = 1;          % uM
m = 3;          % dimensionless
delta = 1;      % /h
multiplier = [0.1 1 10];

% Adaptive controller
r = logspace(log10(0.5), log10(2), 7);
theta = 1;      % uM/h
k = 1;          % /h
beta = 1;       % /h
gamma0 = 100;   % /uM/h

N = length(multiplier);
M = length(r);
y1_high_points = zeros(N,M);
y2_high_points = zeros(N,M);

% Nullclines
y1_lim = linspace(0, 3, 500);
y2_lim = linspace(0, 3, 500);
[Y1, Y2] = meshgrid(y1_lim, y2_lim);

p3 = (Y1.^m)./(Y1.^m + K^m);
p4 = (Y2.^m)./(Y2.^m + K^m);
p5 = Y1./(Y1 + K);

for i = 1:length(multiplier)
    gamma = gamma0*multiplier(i);
    
    for j = 1:length(r)
        zeta = r(j)*k*theta/delta;

        A = gamma;
        B = delta + gamma*(zeta/delta - (k*theta)/(delta^2))*p3;
        C = -(k*theta/delta)*p3;
        u1 = (-B + sqrt(B.^2 - 4*A.*C))./(2*A);

        dy1dt = alpha*p4 - delta*Y1 - beta*u1.*p5;
        dy2dt = alpha*p3 - delta*Y2;
        
        % Find high equilibrium point point
        y1_pts = linspace(0, 3, 3000);
        p3_pts = (y1_pts.^m)./(y1_pts.^m + K^m);
        p5_pts = y1_pts./(y1_pts + K);
        y2_pts = (alpha/delta)*p3_pts;
        p4_pts = (y2_pts.^m)./(y2_pts.^m + K^m);
        B_pts  = delta + gamma*(zeta/delta - (k*theta)/(delta^2))*p3_pts;
        C_pts  = -(k*theta/delta)*p3_pts;
        u1_pts = (-B_pts + sqrt(B_pts.^2 - 4*gamma*C_pts))./(2*gamma);
        
        diff = alpha*p4_pts - delta*y1_pts - beta*u1_pts.*p5_pts;
        idx = find(diff(1:end-1) >= 0 & diff(2:end) < 0, 1, 'last');
        if (isempty(idx) == 1)
            y1_high_points(i,j) = 0;
            y2_high_points(i,j) = 0;
        else
            y1_high_points(i,j) = y1_pts(idx);
            y2_high_points(i,j) = y2_pts(idx);
        end
    end
    
    figure(1)
    subplot(1,2,1);
    hold on;
    colors = colororder;
    h1(i) = plot(r, y1_high_points(i,:), '-o', 'Color', colors(i,:), 'MarkerFaceColor', colors(i,:));
    for l = 1:length(y1_high_points(i,:))
        if y1_high_points(i,l) == 0
            plot(r(l), y1_high_points(i,l), 'o', 'Color', colors(i,:), 'MarkerFaceColor', 'w')
        end
    end

    subplot(1,2,2);
    hold on;
    h2(i) = plot(r, y2_high_points(i,:), '-o', 'Color', colors(i,:), 'MarkerFaceColor', colors(i,:));
    for l = 1:length(y2_high_points(i,:))
        if y2_high_points(i,l) == 0
            plot(r(l), y2_high_points(i,l), 'o', 'Color', colors(i,:), 'MarkerFaceColor', 'w')
        end
    end
end

subplot(1,2,1);
d1 = plot(NaN, NaN, 'o', 'Color', 'k', 'MarkerFaceColor', 'k');
d2 = plot(NaN, NaN, 'o', 'Color', 'k', 'MarkerFaceColor', 'w');
grid on;
xlim([0.5 2]);
ylim([0 3]);
axis square;
xlabel('r');
ylabel('High equilibrium y_1 (\muM)');
legend([h1, d1, d2], '0.1x\gamma', '1x\gamma', '10x\gamma', 'Bistable', 'Monostable', 'Location', 'southwest');
hold off;

subplot(1,2,2);
grid on;
xlim([0.5 2]);
ylim([0 3]);
axis square;
xlabel('r');
ylabel('High equilibrium y_2 (\muM)');
legend([h2, d1, d2], '0.1x\gamma', '1x\gamma', '10x\gamma', 'Bistable', 'Monostable', 'Location', 'southwest');
hold off;
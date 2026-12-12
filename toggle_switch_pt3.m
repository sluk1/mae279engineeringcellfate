% MAE 279B project
%figure 3C1
%changing the control gain

clear;
clc;
close all;

% constants from table 1 of the paper
alpha=2.2;
K=1;
m=3;
delta=1;

%need constants for the controller
beta=1;
gamma=100;
xi=1;
theta=1;
k=1;


n=1000;
Omega=100;
tend=20;


%figure 3c1. what happens when we change the control gain

beta2=3;

results=gillespieresults(beta,gamma,n,Omega,tend,alpha,K,m,delta,xi,theta,k,0);
results2=gillespieresults(beta2,gamma,n,Omega,tend,alpha,K,m,delta,xi,theta,k,0);


% plotting both distributions using the same histogram method
figure(1);

bin_edges=-300:8:300;

% seperate the results depending on which state they ended in
y1_beta1=results(results>0);
y2_beta1=results(results<0);

y1_beta3=results2(results2>0);
y2_beta3=results2(results2<0);


% first plot for beta=1
subplot(1,2,1)
hold on;

histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y2_beta1,bin_edges)/n,...
    'FaceColor','r');

histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y1_beta1,bin_edges)/n,...
    'FaceColor','b');

if any(results==0)
    histogram('BinEdges',bin_edges,...
        'BinCounts',histcounts(results(results==0),bin_edges)/n,...
        'FaceColor',[0.5 0.5 0.5]);
end

title('\beta = 1')
xlabel('y_{1} - y_{2} (molecules)')
ylabel('Probability')
xlim([-300 300])
axis square;
grid on;
hold off;


% same thing now for beta=3
subplot(1,2,2)
hold on;

histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y2_beta3,bin_edges)/n,...
    'FaceColor','r');

histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y1_beta3,bin_edges)/n,...
    'FaceColor','b');

if any(results2==0)
    histogram('BinEdges',bin_edges,...
        'BinCounts',histcounts(results2(results2==0),bin_edges)/n,...
        'FaceColor',[0.5 0.5 0.5]);
end

title('\beta = 3')
xlabel('y_{1} - y_{2} (molecules)')
ylabel('Probability')
xlim([-300 300])
axis square;
grid on;
hold off;


% making sure both graphs have the same y axis lims
% otherwise the comparison of the distribtuions is misleading
subplot(1,2,1)
lim1=ylim;

subplot(1,2,2)
lim2=ylim;

maxlim=max(lim1(2),lim2(2));

subplot(1,2,1)
ylim([0 maxlim])

subplot(1,2,2)
ylim([0 maxlim])


% percent of trajectories that ended with higher y1
highy1_beta1=sum(results>0)/n
highy1_beta3=sum(results2>0)/n
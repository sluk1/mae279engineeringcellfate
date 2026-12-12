% MAE 279B project
% figure 3D1
% effect of changing the adaptive metric r

clear;
clc;
close all;

% constants from table 1 of the paper
alpha=2.2;
K=1;
m=3;
delta=1;

% controller constants
beta=1;
gamma=100;
theta=1;
k=1;


% changing the adaptive metric by changing xi
r1=0.9;
r2=1.1;

% rearranging eqn for r to solve for xi
xi1=r1*k*theta/delta;
xi2=r2*k*theta/delta;


% same assumptions for gillespie as previous figures
n=1000;
Omega=100;
tend=20;


% running gillespie for both values of r
results1=gillespieresults(beta,gamma,n,Omega,tend,alpha,K,m,delta,xi1,theta,k,0);
results2=gillespieresults(beta,gamma,n,Omega,tend,alpha,K,m,delta,xi2,theta,k,0);



% plotting both probability distributions

figure(1);

bin_edges=-300:8:300;

% seperating the results based on what state the cells ended in
y1_r09=results1(results1>0);
y2_r09=results1(results1<0);

y1_r11=results2(results2>0);
y2_r11=results2(results2<0);


% first plot for r=0.9
subplot(1,2,1)
hold on;

% dividing by n to get probaility instead of number of cells
histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y2_r09,bin_edges)/n,...
    'FaceColor','r');

histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y1_r09,bin_edges)/n,...
    'FaceColor','b');

% in case some cells ended with equal amounts of y1 and y2
if any(results1==0)
    histogram('BinEdges',bin_edges,...
        'BinCounts',histcounts(results1(results1==0),bin_edges)/n,...
        'FaceColor',[0.5 0.5 0.5]);
end


title('r = 0.9')
xlabel('y_{1} - y_{2} (molecules)')
ylabel('Probability')
xlim([-300 300])
axis square;
grid on;
hold off;



% same thing for r=1.1
subplot(1,2,2)
hold on;

histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y2_r11,bin_edges)/n,...
    'FaceColor','r');

histogram('BinEdges',bin_edges,...
    'BinCounts',histcounts(y1_r11,bin_edges)/n,...
    'FaceColor','b');

if any(results2==0)
    histogram('BinEdges',bin_edges,...
        'BinCounts',histcounts(results2(results2==0),bin_edges)/n,...
        'FaceColor',[0.5 0.5 0.5]);
end


title('r = 1.1')
xlabel('y_{1} - y_{2} (molecules)')
ylabel('Probability')
xlim([-300 300])
axis square;
grid on;
hold off;



% making sure both plots have same y axis limits
% so we can actually compare the distribtuions
subplot(1,2,1)
yl1=ylim;

subplot(1,2,2)
yl2=ylim;

ymax=max(yl1(2),yl2(2));

subplot(1,2,1)
ylim([0 ymax])

subplot(1,2,2)
ylim([0 ymax])



% finding the percent that ended with high y1 and high y2
highy1_r09=sum(results1>0)/n
highy2_r09=sum(results1<0)/n

highy1_r11=sum(results2>0)/n
highy2_r11=sum(results2<0)/n
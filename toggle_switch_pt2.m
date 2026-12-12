% MAE 279B project
%toggle switch with controller added
%figure 3B2 and 3B3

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
gamma=100; %sequestion rate
xi=1;
theta=1; %production rate const for x
k=1;

% stochastic trajectories using gillespie
n=1000;
Omega=100;
tend=20;
line_alpha=0.08;


%figure 3B2
figure(1);
hold on;

results=gillespieresults(beta,gamma,n,Omega,tend,alpha,K,m,delta,xi,theta,k,1);


% getting the trajectories that were plotted in gillespieresults
lines=findobj(gca,'Type','line');

highy1_pts=[];
highy2_pts=[];
startpt=[];

% changing the colors and getting the end points of the trajs
for i=1:length(lines)

    xx=lines(i).XData;
    yy=lines(i).YData;

    valid=isfinite(xx) & isfinite(yy);
    xx=xx(valid);
    yy=yy(valid);

    if length(xx)<2
        continue
    end

    if isempty(startpt)
        startpt=[xx(1) yy(1)];
    end

    if xx(end)>yy(end)
        highy1_pts(end+1,:)=[xx(end) yy(end)];
        c=[0 0 1];

    elseif yy(end)>xx(end)
        highy2_pts(end+1,:)=[xx(end) yy(end)];
        c=[1 0 0];

    else
        c=[0.5 0.5 0.5];
    end

    set(lines(i),'Color',[c line_alpha],'LineWidth',1);
end


% plot the final position of the cells
h1=scatter(nan,nan,25,'b','filled');
h2=scatter(nan,nan,25,'r','filled');

if ~isempty(highy1_pts)
    h1=scatter(highy1_pts(:,1),highy1_pts(:,2),25,'b','filled');
end

if ~isempty(highy2_pts)
    h2=scatter(highy2_pts(:,1),highy2_pts(:,2),25,'r','filled');
end





% original plot nucclines. a goal is to keep equilibria unaffected.
v=linspace(0,3,300);

% from setting first ode equal to zero and solving for y1
nc1=alpha*K^m./(delta*(K^m+v.^m));

% same thing for y2
nc2=alpha*K^m./(delta*(K^m+v.^m));

plot(nc1,v,'k--','LineWidth',1.8)
plot(v,nc2,'k--','LineWidth',1.8)


% get number of cells that ended up in each state
n1=sum(results(:)>0);
n2=sum(results(:)<0);

xlabel('y_{1} (\muM)');
ylabel('y_{2} (\muM)');

xlim([0 3]);
ylim([0 3]);
axis square;
grid on;
title('');

if ~isempty(startpt)
    legend([h2 h1],...
        {sprintf('High y_2: %d cells',n2),...
        sprintf('High y_1: %d cells',n1)});
else
    legend([h2 h1],...
        {sprintf('High y_2: %d cells',n2),...
        sprintf('High y_1: %d cells',n1)});
end

hold off;



%figure 3B3
% probability distribtuion of y1-y2

figure(2);
hold on;

bin_edges=-300:8:300;

%seperate based on what state the cells ended in
y1_state=results(results>0);
y2_state=results(results<0);

% dividing by total number of simulations so that the
% probabilities are relative to all the cells

if ~isempty(y2_state)
    histogram('BinEdges',bin_edges,...
        'BinCounts',histcounts(y2_state,bin_edges)/n,...
        'FaceColor','r');
end

if ~isempty(y1_state)
    histogram('BinEdges',bin_edges,...
        'BinCounts',histcounts(y1_state,bin_edges)/n,...
        'FaceColor','b');
end

% any cells that ended with the same amount of y1 and y2
if any(results(:)==0)
    histogram('BinEdges',bin_edges,...
        'BinCounts',histcounts(results(results==0),bin_edges)/n,...
        'FaceColor',[0.5 0.5 0.5]);
end

xlabel('y_{1} - y_{2} (molecules)');
ylabel('Probability');

xlim([-300 300]);
axis square;
grid on;
hold off;


% fraction of cells that ended up in each state
highy1=sum(results(:)>0)/n
highy2=sum(results(:)<0)/n
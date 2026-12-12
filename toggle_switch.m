% MAE 279B project

%starting with toggle switch without controller.
%figure 3a2 and 3a3. showing paths and probaility distributions

clear;
clc;
close all;

% constants from table 1 of the paper
alpha=2.2;
K=1;
m=3;
delta=1;


% stochastic trajectories for fig 3A2
% using the gillespie method mentioned in the paper

rng(1); % so the random results are repeatable

n=1000;
Omega=100; % converting concentrations to molecule counts
tend=20;
line_alpha=0.08;

%this will save results y1-y2 to make plot for probability distribution 3A3
results=zeros(n,1);

% saving the end points for the plots later
highy1_pts=[];
highy2_pts=[];
equal_pts=[];

figure(1);
hold on;

for i=1:n

    % initial conditions start at zero
    z=[0 0];
    t=0;

    % saving the concentrations to plot later
    y1plot=0;
    y2plot=0;

    steps=0;

    while t<tend

        y1=z(1);
        y2=z(2);

        % reaction rates. production depends on the other species
        % decay depends on how much of the species there is

        a1=alpha*Omega*K^m/(K^m+(y2/Omega)^m); % make y1
        a2=delta*y1; % remove y1
        a3=alpha*Omega*K^m/(K^m+(y1/Omega)^m); % make y2
        a4=delta*y2; % remove y2

        rates=[a1 a2 a3 a4];
        total=sum(rates);

        % gillespie uses a random time until the next reaction
        dt=-log(rand)/total;

        %ending if time is greater than our defined time
        if t+dt>tend
            break
        end

        % choose which reaction actually happens
        r=rand*total;
        reaction=find(cumsum(rates)>=r,1);

        if reaction==1
            z(1)=z(1)+1;
        elseif reaction==2
            z(1)=z(1)-1;
        elseif reaction==3
            z(2)=z(2)+1;
        else
            z(2)=z(2)-1;
        end

        t=t+dt;
        steps=steps+1;

        % only saving every 10 reactions so the plot isnt huge
        if mod(steps,10)==0
            y1plot(end+1)=z(1)/Omega;
            y2plot(end+1)=z(2)/Omega;
        end

    end

    % add the final point too
    y1plot(end+1)=z(1)/Omega;
    y2plot(end+1)=z(2)/Omega;

    final_y1=z(1)/Omega;
    final_y2=z(2)/Omega;


    % paper uses blue for high y1 and red for high y2
    % also save the final positions seperately
    if z(1)>z(2)
        highy1_pts(end+1,:)=[final_y1 final_y2];
        plot(y1plot,y2plot,'Color',[0 0 1 line_alpha],'LineWidth',1);
    elseif z(2)>z(1)
        highy2_pts(end+1,:)=[final_y1 final_y2];
        plot(y1plot,y2plot,'Color',[1 0 0 line_alpha],'LineWidth',1);
    else
        equal_pts(end+1,:)=[final_y1 final_y2];
        plot(y1plot,y2plot,'Color',[0.5 0.5 0.5 line_alpha],'LineWidth',1);
    end


    %storing y1-y2 for probability plot
    results(i)=z(1)-z(2);

end


% plotting the final position of all the cells
h1=scatter(nan,nan,25,'b','filled');
h2=scatter(nan,nan,25,'r','filled');

if ~isempty(highy1_pts)
    h1=scatter(highy1_pts(:,1),highy1_pts(:,2),25,'b','filled');
end

if ~isempty(highy2_pts)
    h2=scatter(highy2_pts(:,1),highy2_pts(:,2),25,'r','filled');
end

if ~isempty(equal_pts)
    scatter(equal_pts(:,1),equal_pts(:,2),25,[0.5 0.5 0.5],'filled');
end





% nullclines. this gives the clean line intersections for equilibria

v=linspace(0,3,300);

% from setting the first ode equal to zero and solving for y1
nc1=alpha*K^m./(delta*(K^m+v.^m));

% same for second ode except solving for y2
nc2=alpha*K^m./(delta*(K^m+v.^m));


plot(nc1,v,'k--','LineWidth',1.8);
plot(v,nc2,'k--','LineWidth',1.8);


% number of cells that ended in each state
n1=sum(results>0);
n2=sum(results<0);

xlabel('y_{1} (\muM)');
ylabel('y_{2} (\muM)');
xlim([0 3]);
ylim([0 3]);
axis square;
grid on;

legend([h2 h1 ],{sprintf('High y_2: %d cells',n2),...
    sprintf('High y_1: %d cells',n1)});

hold off;



%figure 3A3. plotting the probaility distribution

figure(2);
hold on;

bin_edges=-300:8:300;

%seperate the results based on which state they end up in
y1_state=results(results>0);
y2_state=results(results<0);

% dividing by n so the probaility is relative to all 1000 cells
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

% in case there are any cells with the same amount of y1 and y2
if any(results==0)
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



% finding the percent that ended with more y1 or y2. displays this in
% command window
highy1=sum(results>0)/n
highy2=sum(results<0)/n




% original toggle switch eqns from section 2.1.2
function dz=toggle(t,z,alpha,K,m,delta)

    y1=z(1);
    y2=z(2);

    % each species inhibits production of the other and both have the same decay rate
    dy1=alpha*K^m/(K^m+y2^m)-delta*y1;
    dy2=alpha*K^m/(K^m+y1^m)-delta*y2;

    dz=[dy1;dy2];

end
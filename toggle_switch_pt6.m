% MAE 279B project
% figure 3D2
% effect of adaptive metric and sequestration on equilibrium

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
theta=1;
k=1;

% varying r and gamma for figure 3D2
rs=0.4:0.05:2;
gammas=[10 100 1000];

% storing equilibrium values for both plots
y1eq=zeros(length(gammas),length(rs));
y2eq=zeros(length(gammas),length(rs));

% storing number of stable equilibria
nstable=zeros(length(gammas),length(rs));

% range of possible y1 values to look for roots
v=linspace(0,8,10000);


for i=1:length(gammas)

    gamma=gammas(i);

    for j=1:length(rs)

        r=rs(j);

        % changing xi to get the desired adaptive metric
        xi=r*k*theta/delta;

        % equation we got from setting all 5 odes equal to zero
        F=@(y1) steadyerror(y1,alpha,K,m,delta,beta,gamma,xi,theta,k);

        % evaluating the function over the range of y1 values
        values=F(v);

        rootsfound=[];

        % looking for sign changes to find all the equilibria
        for l=1:length(v)-1

            if values(l)==0
                rootsfound(end+1)=v(l);

            elseif values(l)*values(l+1)<0

                root=fzero(F,[v(l) v(l+1)]);
                rootsfound(end+1)=root;

            end

        end

        rootsfound=unique(rootsfound);

        % now need to see which of these are actually stable
        stable=[];

        for l=1:length(rootsfound)

            y1=rootsfound(l);

            % solving for the other species using y1
            [y2,u1,u2,x]=steadyspecies(y1,alpha,K,m,delta,gamma,xi,theta,k);

            % derivative of hill functions for jacobian
            dq1=-m*K^m*y1^(m-1)/(K^m+y1^m)^2;
            dq2=-m*K^m*y2^(m-1)/(K^m+y2^m)^2;

            % jacobian of the 5 controlled odes
            J=[-delta, alpha*dq2, beta, 0, 0;
                alpha*dq1, -delta, 0, 0, 0;
                0, 0, -delta-gamma*u2, -gamma*u1, k;
                xi*dq1, 0, -gamma*u2, -delta-gamma*u1, 0;
                theta*dq1, 0, 0, 0, -delta];

            eigenvalues=eig(J);

            % stable if all eigenvalues have negative real parts
            if all(real(eigenvalues)<0)

                stable(end+1,:)=[y1 y2];

            end

        end

        % number of stable equilibria
        nstable(i,j)=size(stable,1);

        % finding the highest equilibrium for each species
        % if monostable, both come from the only remaining equilibrium
        if ~isempty(stable)

            y1eq(i,j)=max(stable(:,1));
            y2eq(i,j)=max(stable(:,2));

        else

            y1eq(i,j)=NaN;
            y2eq(i,j)=NaN;

        end

    end

end



% plotting the results for figure 3D2

figure(1);

% same colors as the previous figure and mutual activation
colors=colororder;

% dont need a marker at every single point
pts=1:4:length(rs);


% high y1 equilibrium
subplot(1,2,1)
hold on;

for i=1:length(gammas)

    h1(i)=plot(rs,y1eq(i,:),'-o','Color',colors(i,:),...
        'MarkerFaceColor',colors(i,:),'MarkerIndices',pts);

    % changing the marker to empty if its monostable
    for j=pts

        if nstable(i,j)==1

            plot(rs(j),y1eq(i,j),'o','Color',colors(i,:),...
                'MarkerFaceColor','w');

        end

    end

end


% extra points for showing stability in the legend
d1=plot(NaN,NaN,'o','Color','k','MarkerFaceColor','k');
d2=plot(NaN,NaN,'o','Color','k','MarkerFaceColor','w');

grid on;
xlim([0.4 2]);
ylim([0 3]);
axis square;

xlabel('r');
ylabel('High equilibrium y_1 (\muM)');

legend([h1 d1 d2],'0.1x\gamma','1x\gamma','10x\gamma',...
    'Bistable','Monostable','Location','southwest');

hold off;



% high y2 equilibrium
subplot(1,2,2)
hold on;

for i=1:length(gammas)

    h2(i)=plot(rs,y2eq(i,:),'-o','Color',colors(i,:),...
        'MarkerFaceColor',colors(i,:),'MarkerIndices',pts);

    % same thing as previous plot. checking number of stable equilibriums
    for j=pts

        if nstable(i,j)==1

            plot(rs(j),y2eq(i,j),'o','Color',colors(i,:),...
                'MarkerFaceColor','w');

        end

    end

end


% markers for legend on second plot
d3=plot(NaN,NaN,'o','Color','k','MarkerFaceColor','k');
d4=plot(NaN,NaN,'o','Color','k','MarkerFaceColor','w');

grid on;
xlim([0.4 2]);
ylim([0 3]);
axis square;

xlabel('r');
ylabel('High equilibrium y_2 (\muM)');

legend([h2 d3 d4],'0.1x\gamma','1x\gamma','10x\gamma',...
    'Bistable','Monostable','Location','southwest');

hold off;




% finding all the species in terms of y1
function [y2,u1,u2,x]=steadyspecies(y1,alpha,K,m,delta,gamma,xi,theta,k)

    q=K^m./(K^m+y1.^m);

    % from setting dy2/dt and dx/dt equal to zero
    y2=alpha*q/delta;
    x=theta*q/delta;

    f1=k*x;
    f2=xi*q;

    % coefficients of quadratic for u1
    A=(f2-f1)/delta+delta/gamma;
    B=-f1/gamma;

    % positive solution from quadratic formula
    u1=(-A+sqrt(A.^2-4*B))/2;

    % from setting du2/dt equal to zero
    u2=f2./(delta+gamma*u1);

end



% remaining equilibrium equation that we need to solve for y1
function F=steadyerror(y1,alpha,K,m,delta,beta,gamma,xi,theta,k)

    [y2,u1,u2,x]=steadyspecies(y1,alpha,K,m,delta,gamma,xi,theta,k);

    % first ode needs to equal zero
    F=alpha*K^m./(K^m+y2.^m)-delta*y1+beta*u1;

end
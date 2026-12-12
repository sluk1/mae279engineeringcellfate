% MAE 279B project
% figure 4C1-C4

clear;
clc;
close all;

% constants
alpha=2.2;
K=1;
m=3;
delta=1;

beta=1;
gamma=100;
xi=1;
theta=1;
k=1;
alpha3=2.2;

ratios=0.3:0.05:3;

% saving results for the 3 different systems now
% 1 is uncontrolled, 2 is adaptive and 3 is self activation
y1eq=NaN(2,length(ratios),3);
y2eq=NaN(2,length(ratios),3);
nstable=zeros(2,length(ratios),3);

v=linspace(0,15,10000);

q=@(y) K^m./(K^m+y.^m);


for i=1:2
    for j=1:length(ratios)

        ratio=ratios(j);

        % same thing as fig 4b
        if i==1
            alpha1=alpha;
            alpha2=ratio*alpha1;
        else
            alpha2=alpha;
            alpha1=alpha2/ratio;
        end

        y2func=@(y1) alpha2*q(y1)/delta;

        % solving for the other species like we did in fig 3
        % using y2 instead of y1 now for positive feedback
        xfunc=@(y1) theta*q(y2func(y1))/delta;

        f1=@(y1) k*xfunc(y1);
        f2=@(y1) xi*q(y2func(y1));

        A=@(y1) (f2(y1)-f1(y1))/delta+delta/gamma;
        B=@(y1) -f1(y1)/gamma;

        u1func=@(y1) (-A(y1)+sqrt(A(y1).^2-4*B(y1)))/2;
        u2func=@(y1) f2(y1)./(delta+gamma*u1func(y1));


        % going thru all 3 systems for each ratio
        for s=1:3

            if s==1
                %uncontrolled
                F=@(y1) alpha1*q(y2func(y1))-delta*y1;

            elseif s==2
                % adaptive controller
                F=@(y1) alpha1*q(y2func(y1))-delta*y1 ...
                    +beta*u1func(y1);

            else
                % added self activation term
                F=@(y1) alpha1*q(y2func(y1))-delta*y1 ...
                    +alpha3*y1.^m./(K^m+y1.^m);
            end


            % finding the roots again
            values=F(v);
            rootsfound=[];

            for l=1:length(v)-1
                if values(l)==0
                    rootsfound(end+1)=v(l);
                elseif values(l)*values(l+1)<0
                    root=fzero(F,[v(l) v(l+1)]);
                    rootsfound(end+1)=root;
                end
            end

            rootsfound=unique(rootsfound);
            stable=[];


            % checking which of the solns are stable
            for l=1:length(rootsfound)

                y1=rootsfound(l);
                y2=y2func(y1);

                dq1=-m*K^m*y1^(m-1)/(K^m+y1^m)^2;
                dq2=-m*K^m*y2^(m-1)/(K^m+y2^m)^2;

                if s==1

                    J=[-delta, alpha1*dq2;
                       alpha2*dq1, -delta];

                elseif s==2

                    u1=u1func(y1);
                    u2=u2func(y1);

                    % slightly different jacobian from fig 3 since we
                    % are using y2 for the controller now
                    J=[-delta, alpha1*dq2, beta, 0, 0;
                       alpha2*dq1, -delta, 0, 0, 0;
                       0, 0, -delta-gamma*u2, -gamma*u1, k;
                       0, xi*dq2, -gamma*u2, -delta-gamma*u1, 0;
                       0, theta*dq2, 0, 0, -delta];

                else

                    % derivative of the new self activation term
                    da=m*K^m*y1^(m-1)/(K^m+y1^m)^2;

                    J=[-delta+alpha3*da, alpha1*dq2;
                       alpha2*dq1, -delta];

                end

                eigenvalues=eig(J);

                if all(real(eigenvalues)<0)
                    stable(end+1,:)=[y1 y2];
                end
            end

            nstable(i,j,s)=size(stable,1);

            % saving the high eq values for each species
            if ~isempty(stable)
                y1eq(i,j,s)=max(stable(:,1));
                y2eq(i,j,s)=max(stable(:,2));
            end

        end
    end
end




%plotting stuff

% gray for uncontrolled like fig 4b. blue for adaptive and red
% for the self activation
colors=[0.6 0.6 0.6;
        0 0.45 0.74;
        0.85 0.1 0.1];

figure(1);


% fig 4c1
subplot(2,2,1)
hold on;

for s=1:3
    plotequilibrium(ratios,y1eq(1,:,s),nstable(1,:,s),colors(s,:))
end

title('Varying \alpha_2')
xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_1 (\muM)')
xlim([0.3 3])
axis square;
grid on;
hold off;



% fig 4c2
subplot(2,2,3)
hold on;

for s=1:3
    plotequilibrium(ratios,y2eq(1,:,s),nstable(1,:,s),colors(s,:))
end

xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_2 (\muM)')
xlim([0.3 3])
axis square;
grid on;
hold off;



% fig 4c3. varying alpha1 now
subplot(2,2,2)
hold on;

for s=1:3
    plotequilibrium(ratios,y1eq(2,:,s),nstable(2,:,s),colors(s,:))
end

title('Varying \alpha_1')
xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_1 (\muM)')
xlim([0.3 3])
axis square;
grid on;
hold off;



% fig 4c4
subplot(2,2,4)
hold on;

for s=1:3
    plotequilibrium(ratios,y2eq(2,:,s),nstable(2,:,s),colors(s,:))
end

xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_2 (\muM)')
xlim([0.3 3])
axis square;
grid on;


% extra lines and markers for legend
h1=plot(NaN,NaN,'-o','Color',colors(1,:),...
    'MarkerFaceColor',colors(1,:));

h2=plot(NaN,NaN,'-o','Color',colors(2,:),...
    'MarkerFaceColor',colors(2,:));

h3=plot(NaN,NaN,'-o','Color',colors(3,:),...
    'MarkerFaceColor',colors(3,:));

h4=plot(NaN,NaN,'ko','MarkerFaceColor','k');
h5=plot(NaN,NaN,'ko','MarkerFaceColor','w');

% only add tristable to legend if theres actually 3 stable eqs
if any(nstable(:)==3)

    h6=plot(NaN,NaN,'kd','MarkerFaceColor','k');

    legend([h1 h2 h3 h4 h5 h6],...
        'Uncontrolled','Adaptive','Self activation',...
        'Bistable','Monostable','Tristable','Location','best')

else

    legend([h1 h2 h3 h4 h5],...
        'Uncontrolled','Adaptive','Self activation',...
        'Bistable','Monostable','Location','best')

end

hold off;




% making sure the two graphs for y1 have the same y axis lims
subplot(2,2,1)
yl1=ylim;

subplot(2,2,2)
yl2=ylim;

ymax=max(yl1(2),yl2(2));

subplot(2,2,1)
ylim([0 ymax])

subplot(2,2,2)
ylim([0 ymax])


% same thing for the y2 plots
subplot(2,2,3)
yl1=ylim;

subplot(2,2,4)
yl2=ylim;

ymax=max(yl1(2),yl2(2));

subplot(2,2,3)
ylim([0 ymax])

subplot(2,2,4)
ylim([0 ymax])




% same plotting function from 4b but included tristabilty
function plotequilibrium(ratios,yeq,nstable,color)

    plot(ratios,yeq,'Color',color,'LineWidth',1)

    % only showing markers every 4 points so its not too messy
    for j=1:4:length(ratios)

        if nstable(j)==2

            plot(ratios(j),yeq(j),'o','Color',color,...
                'MarkerFaceColor',color)

        elseif nstable(j)==1

            plot(ratios(j),yeq(j),'o','Color',color,...
                'MarkerFaceColor','w')

        elseif nstable(j)==3

            plot(ratios(j),yeq(j),'d','Color',color,...
                'MarkerFaceColor',color)

        end

    end
end
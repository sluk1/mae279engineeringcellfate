% MAE 279B project
% figure 4D

clear;
clc;
close all;

% constants
alpha=2.2;
K=1;
m=3;
delta=1;

gamma=100;
xi=1;
theta=1;
k=1;

betas=[0 1 6];
alpha3vals=[1.1 2.2 4.4];

ratios=0.3:0.05:3;

q=@(y) K^m./(K^m+y.^m);
dq=@(y) -m*K^m*y.^(m-1)./(K^m+y.^m).^2;

% saving eq values for adaptive controller
y1ad=NaN(length(betas),length(ratios));
y2ad=y1ad;
nstablead=zeros(size(y1ad));

v=linspace(0,15,10000);


% D1 and D2 double adaptive controller

for i=1:length(betas)

    beta=betas(i);

    for j=1:length(ratios)

        alpha1=alpha;
        alpha2=alpha1*ratios(j);

        % same quadratic eqn from fig 3
        f1=@(y) k*theta*q(y)/delta;
        f2=@(y) xi*q(y);

        A=@(y) (f2(y)-f1(y))/delta+delta/gamma;
        B=@(y) -f1(y)/gamma;

        u1func=@(y) (-A(y)+sqrt(A(y).^2-4*B(y)))/2;
        u2func=@(y) f2(y)./(delta+gamma*u1func(y));

        % both species have the extra control term now
        y2func=@(y1) (alpha2*q(y1)+beta*u1func(y1))/delta;

        F=@(y1) alpha1*q(y2func(y1))-delta*y1 ...
            +beta*u1func(y2func(y1));


        % finding roots like before
        values=F(v);
        rootsfound=[];

        for l=1:length(v)-1

            if values(l)==0
                rootsfound(end+1)=v(l);

            elseif values(l)*values(l+1)<0
                rootsfound(end+1)=fzero(F,[v(l) v(l+1)]);
            end

        end

        rootsfound=unique(rootsfound);
        stable=[];


        for l=1:length(rootsfound)

            y1=rootsfound(l);
            y2=y2func(y1);

            u1=u1func(y2);
            u2=u2func(y2);

            % species from second controller
            u1p=u1func(y1);
            u2p=u2func(y1);

            dq1=dq(y1);
            dq2=dq(y2);

            % 8x8 jacobain now since theres 2 controllers
            % y1 y2 u1 u2 x u1p u2p xp

            J=[-delta, alpha1*dq2, beta, 0, 0, 0, 0, 0;
               alpha2*dq1, -delta, 0, 0, 0, beta, 0, 0;
               0, 0, -delta-gamma*u2, -gamma*u1, k, 0, 0, 0;
               0, xi*dq2, -gamma*u2, -delta-gamma*u1, 0, 0, 0, 0;
               0, theta*dq2, 0, 0, -delta, 0, 0, 0;
               0, 0, 0, 0, 0, -delta-gamma*u2p, -gamma*u1p, k;
               xi*dq1, 0, 0, 0, 0, -gamma*u2p, -delta-gamma*u1p, 0;
               theta*dq1, 0, 0, 0, 0, 0, 0, -delta];

            eigenvalues=eig(J);

            if all(real(eigenvalues)<0)
                stable(end+1,:)=[y1 y2];
            end

        end

        nstablead(i,j)=size(stable,1);

        if ~isempty(stable)
            y1ad(i,j)=max(stable(:,1));
            y2ad(i,j)=max(stable(:,2));
        end

    end
end




% double self activation D3 and D4

y1self=NaN(length(alpha3vals),length(ratios));
y2self=y1self;
nstableself=zeros(size(y1self));

v=linspace(0,15,20000);

for i=1:length(alpha3vals)

    alpha3=alpha3vals(i);

    for j=1:length(ratios)

        alpha1=alpha;
        alpha2=alpha1*ratios(j);

        % rearranging the two equilbrium eqns
        h=@(y1) delta*y1-alpha3*y1.^m./(K^m+y1.^m);

        y2func=@(y1) (alpha2*q(y1) ...
            +alpha3*(1-h(y1)/alpha1))/delta;

        F=@(y1) h(y1).*(K^m+y2func(y1).^m)-alpha1*K^m;

        values=F(v);
        rootsfound=[];

        % finding all the roots again
        for l=1:length(v)-1

            if values(l)==0
                root=v(l);

            elseif values(l)*values(l+1)<0
                root=fzero(F,[v(l) v(l+1)]);

            else
                continue
            end

            % getting rid of solns that dont make physical sense
            if root>=0 && y2func(root)>=0
                rootsfound(end+1)=root;
            end

        end

        rootsfound=uniquetol(rootsfound,1e-7);
        stable=[];


        % check stability
        for l=1:length(rootsfound)

            y1=rootsfound(l);
            y2=y2func(y1);

            dq1=dq(y1);
            dq2=dq(y2);

            % derivatives of the self activation terms
            da1=-dq1;
            da2=-dq2;

            J=[-delta+alpha3*da1, alpha1*dq2;
               alpha2*dq1, -delta+alpha3*da2];

            eigenvalues=eig(J);

            if all(real(eigenvalues)<0)
                stable(end+1,:)=[y1 y2];
            end

        end

        nstableself(i,j)=size(stable,1);

        % saving high eq values
        if ~isempty(stable)
            y1self(i,j)=max(stable(:,1));
            y2self(i,j)=max(stable(:,2));
        end

    end
end




% plotting stuff

% gray for uncontrolled and shades of blue for adaptive
% keeping it consistent with fig 4c
colorsad=[0.6 0.6 0.6;
          0.4 0.65 0.86;
          0 0.45 0.74];

% different shades of red for self activation
colorsself=[0.95 0.65 0.55;
            0.9 0.35 0.25;
            0.85 0.1 0.1];

figure(1);



% fig 4d1
subplot(2,2,1)
hold on;

for i=1:length(betas)
    plotequilibrium(ratios,y1ad(i,:),nstablead(i,:),colorsad(i,:))
end

title('Double adaptive controller')
xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_1 (\muM)')
xlim([0.3 3])
axis square;
grid on;


% legend for the different beta vals
h1=plot(NaN,NaN,'-o','Color',colorsad(1,:),...
    'MarkerFaceColor',colorsad(1,:));

h2=plot(NaN,NaN,'-o','Color',colorsad(2,:),...
    'MarkerFaceColor',colorsad(2,:));

h3=plot(NaN,NaN,'-o','Color',colorsad(3,:),...
    'MarkerFaceColor',colorsad(3,:));

legend([h1 h2 h3],'Uncontrolled','\beta = 1','\beta = 6',...
    'Location','best')

hold off;



% D2
subplot(2,2,3)
hold on;

for i=1:length(betas)
    plotequilibrium(ratios,y2ad(i,:),nstablead(i,:),colorsad(i,:))
end

xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_2 (\muM)')
xlim([0.3 3])
axis square;
grid on;
hold off;



% fig 4d3 self activation
subplot(2,2,2)
hold on;

for i=1:length(alpha3vals)
    plotequilibrium(ratios,y2self(i,:),nstableself(i,:),colorsself(i,:))
end

title('Double self activation')
xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_2 (\muM)')
xlim([0.3 3])
axis square;
grid on;


% legend for the different values of alpha3
h1=plot(NaN,NaN,'-o','Color',colorsself(1,:),...
    'MarkerFaceColor',colorsself(1,:));

h2=plot(NaN,NaN,'-o','Color',colorsself(2,:),...
    'MarkerFaceColor',colorsself(2,:));

h3=plot(NaN,NaN,'-o','Color',colorsself(3,:),...
    'MarkerFaceColor',colorsself(3,:));

legend([h1 h2 h3],'0.5x\alpha_3','1x\alpha_3','2x\alpha_3',...
    'Location','best')

hold off;



% D4
subplot(2,2,4)
hold on;

for i=1:length(alpha3vals)
    plotequilibrium(ratios,y1self(i,:),nstableself(i,:),colorsself(i,:))
end

xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_1 (\muM)')
xlim([0.3 3])
axis square;
grid on;


% extra markers for the legend showing the stability
h1=plot(NaN,NaN,'ko','MarkerFaceColor','k');
h2=plot(NaN,NaN,'ko','MarkerFaceColor','w');
h3=plot(NaN,NaN,'kd','MarkerFaceColor','k');

legend([h1 h2 h3],'Bistable','Monostable','Tristable',...
    'Location','best')

hold off;




% finding the range of bistabilty for adaptive controller
for i=1:length(betas)

    range=ratios(nstablead(i,:)==2);

    if ~isempty(range)
        disp(['beta = ' num2str(betas(i))])
        disp([min(range) max(range)])
    end

end




% plotting function like before but added tristability
function plotequilibrium(ratios,yeq,nstable,color)

    plot(ratios,yeq,'Color',color,'LineWidth',1)

    % only doing markers every 4 points so graph isnt too crowded
    for j=1:4:length(ratios)

        if nstable(j)==1

            plot(ratios(j),yeq(j),'o','Color',color,...
                'MarkerFaceColor','w')

        elseif nstable(j)==2

            plot(ratios(j),yeq(j),'o','Color',color,...
                'MarkerFaceColor',color)

        elseif nstable(j)==3

            plot(ratios(j),yeq(j),'d','Color',color,...
                'MarkerFaceColor',color)

        end

    end
end
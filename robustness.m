% MAE 279B project
% figure 4B1-B4
% looking at robustness of original toggle switch

clear;
clc;
close all;

% constants from table 1 of the paper
alpha=2.2;
K=1;
m=3;
delta=1;

% range of ratios from the graph in the paper
ratios=0.3:0.05:3;

% need to save two sets of eq values for each species since we vary both alphas seperately
y1eq=zeros(2,length(ratios));
y2eq=zeros(2,length(ratios));

% storing number of stable equilibria
nstable=zeros(2,length(ratios));

% range of possible y1 values to look for roots
v=linspace(0,10,10000);


% doing this twice. once changing alpha2 and once changing alpha1
for i=1:2

    for j=1:length(ratios)

        ratio=ratios(j);

        if i==1

            % B1 and B2. keeping alpha1 the same and solving for alpha2 based on the ratio
            alpha1=alpha;
            alpha2=ratio*alpha1;

        else

            % B3 and B4. same thing but now alpha2 is const
            alpha2=alpha;
            alpha1=alpha2/ratio;

        end


        % only 2 eqns this time since there is no controller. solving for y2 first
        y2func=@(y1) alpha2*K^m./(delta*(K^m+y1.^m));

        % plug this into other eqn so we only have y1 as an unknown
        F=@(y1) alpha1*K^m./(K^m+y2func(y1).^m)-delta*y1;

        values=F(v);

        rootsfound=[];

        % looking for sign changes to find all equilibria
        for l=1:length(v)-1

            if values(l)==0
                rootsfound(end+1)=v(l);

            elseif values(l)*values(l+1)<0

                root=fzero(F,[v(l) v(l+1)]);
                rootsfound(end+1)=root;

            end

        end

        rootsfound=unique(rootsfound);


        % now need to see which equilibria are stable
        stable=[];

        for l=1:length(rootsfound)

            y1=rootsfound(l);
            y2=y2func(y1);

            % derivatives of hill functions
            dq1=-m*K^m*y1^(m-1)/(K^m+y1^m)^2;
            dq2=-m*K^m*y2^(m-1)/(K^m+y2^m)^2;

            % much simpler jacobian than fig 3 since we only have 2 species
            J=[-delta, alpha1*dq2;
                alpha2*dq1, -delta];

            eigenvalues=eig(J);

            % stable if all eigenvalues have negative real parts
            if all(real(eigenvalues)<0)

                stable(end+1,:)=[y1 y2];

            end

        end


        % number of stable equilibria
        nstable(i,j)=size(stable,1);

        % finding highest equilibrium for each species
        % if monostable both come from remaining equilibrium
        if ~isempty(stable)

            y1eq(i,j)=max(stable(:,1));
            y2eq(i,j)=max(stable(:,2));

        else

            y1eq(i,j)=NaN;
            y2eq(i,j)=NaN;

        end

    end

end




% plotting all 4 graphs. keeping them gray since its uncontrolled

color=[0.6 0.6 0.6];

figure(1);


% figure 4B1
% changing alpha2 and looking at high y1 eq
subplot(2,2,1)
hold on;

plotequilibrium(ratios,y1eq(1,:),nstable(1,:),color)

title('Varying \alpha_2')
xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_1 (\muM)')
xlim([0.3 3])
ylim([0 2.5])
axis square;
grid on;
hold off;



% figure 4B2. same data but looking at y2 instead
subplot(2,2,3)
hold on;

plotequilibrium(ratios,y2eq(1,:),nstable(1,:),color)

xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_2 (\muM)')
xlim([0.3 3])
ylim([0 7])
axis square;
grid on;
hold off;



% figure 4B3. now using second row of data since alpha1 was varied
subplot(2,2,2)
hold on;

plotequilibrium(ratios,y1eq(2,:),nstable(2,:),color)

title('Varying \alpha_1')
xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_1 (\muM)')
xlim([0.3 3])
ylim([0 8])
axis square;
grid on;
hold off;



% figure 4B4
subplot(2,2,4)
hold on;

plotequilibrium(ratios,y2eq(2,:),nstable(2,:),color)

xlabel('\alpha_2/\alpha_1')
ylabel('High equilibrium y_2 (\muM)')
xlim([0.3 3])
ylim([0 2.5])
axis square;
grid on;


% extra markers for the legend. same as the previous figs
h1=plot(NaN,NaN,'o','Color','k','MarkerFaceColor','k');
h2=plot(NaN,NaN,'o','Color','k','MarkerFaceColor','w');

legend([h1 h2],'Bistable','Monostable','Location','southwest');

hold off;




% want to see the actual range of ratios where we still have 2 stable eqs
range1=ratios(nstable(1,:)==2);
range2=ratios(nstable(2,:)==2);

% comparing these values to what was reported in paper
varying_alpha2=[min(range1) max(range1)]
varying_alpha1=[min(range2) max(range2)]




% made this a function so i dont have to repeat the plotting stuff 4 times
function plotequilibrium(ratios,yeq,nstable,color)

    plot(ratios,yeq,'Color',color,'LineWidth',1)

    % only plotting a circle every 4 points so graph isnt too crowded
    for j=1:4:length(ratios)

        if nstable(j)==2

            plot(ratios(j),yeq(j),'o','Color',color,...
                'MarkerFaceColor',color)

        elseif nstable(j)==1

            plot(ratios(j),yeq(j),'o','Color',color,...
                'MarkerFaceColor','w')

        end

    end

end
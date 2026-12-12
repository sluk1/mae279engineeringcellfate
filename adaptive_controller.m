% MAE 279B project
% fig 2D

clear;
clc;
close all;

% same controller constants from fig 3
xi=1;
theta=1;
k=1;
delta=1;
gamma=100;

gammas=[0.1 1 10]*gamma;

tstep=2;
tend=10;

figure;

% step input
subplot(1,2,1)
stairs([0 tstep tend],[1 0 0],'k','LineWidth',2)
xlabel('time (h)')
ylabel('y')
title('Controller input')
xlim([0 10])
ylim([0 1.1])
grid on


% controller response
subplot(1,2,2)
hold on

colors=[1 0.82 0.55;
        1 0.5 0.25;
        0.8 0.2 0];

for i=1:length(gammas)

    g=gammas(i);

    % before the step, y is 1
    y=1;

    F=@(t,z) [k*z(3)-delta*z(1)-g*z(1)*z(2);
              xi*y-delta*z(2)-g*z(1)*z(2);
              theta*y-delta*z(3)];

    [t1,z1]=ode45(F,linspace(0,tstep,500),[0 0 0]);


    % y drops to zero at t=2
    y=0;

    F=@(t,z) [k*z(3)-delta*z(1)-g*z(1)*z(2);
              xi*y-delta*z(2)-g*z(1)*z(2);
              theta*y-delta*z(3)];

    % final values from before the step are the new ICs
    [t2,z2]=ode45(F,linspace(tstep,tend,1000),z1(end,:));


    % combining the two solns
    tplot=[t1;t2];
    u1plot=[z1(:,1);z2(:,1)];

    plot(tplot,u1plot,'Color',colors(i,:),'LineWidth',2)

end


% approximation from eqn 4
t=linspace(0,tend,2000);

u1approx=-xi*t.*exp(-delta*t);

ind=t>=tstep;

u1approx(ind)=u1approx(ind) ...
    +xi*(t(ind)-tstep).*exp(-delta*(t(ind)-tstep));

% cant have negative concentration
u1approx=max(0,u1approx);

plot(t,u1approx,'k--','LineWidth',1.5)

xlabel('time (h)')
ylabel('u_1')
title('Controller output')
xlim([0 10])
grid on

legend('0.1\gamma','1\gamma','10\gamma',...
    'Approximation','Location','best')


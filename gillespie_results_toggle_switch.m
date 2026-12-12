% MAE 279B project
% gillespie method for toggle switch with controller

function results=gillespieresults(beta,gamma,n,Omega,tend,alpha,K,m,delta,xi,theta,k,plotpaths)

    results=zeros(n,1);
    rng(1); % so the random results are repeatable

    for i=1:n

        % initial conditions start at zero [y1 y2 u1 u2 x]
        z=[0 0 0 0 0];
        t=0;

        % saving the concentrations to plot later
        y1plot=0;
        y2plot=0;

        steps=0;

        while t<tend

            y1=z(1);
            y2=z(2);
            u1=z(3);
            u2=z(4);
            x=z(5);

            % reaction rates. from the toggle switch eqns. production depends on the other species
            % decay depends on how much of the species there is

            a1=alpha*Omega*K^m/(K^m+(y2/Omega)^m); % make y1
            a2=delta*y1; % remove y1
            a3=alpha*Omega*K^m/(K^m+(y1/Omega)^m); % make y2
            a4=delta*y2; % remove y2

            %controller added reaction rates
            a5=theta*Omega*K^m/(K^m+(y1/Omega)^m); % make x
            a6=delta*x; % remove x
            a7=xi*Omega*K^m/(K^m+(y1/Omega)^m); % make u2
            a8=delta*u2; % remove u2
            a9=k*x; % make u1
            a10=delta*u1; % remove u1
            a11=beta*u1; % make y1 from the controller
            a12=gamma*u1*u2/Omega; % sequestration


            rates=[a1 a2 a3 a4 a5 a6 a7 a8 a9 a10 a11 a12];
            total=sum(rates);

            % gillespie uses a random time until the next reaction
            dt=-log(rand)/total;

            if t+dt>tend
                break
            end

            % picking a reaction based on its rate
            r=rand*total;
            reaction=find(cumsum(rates)>=r,1);

            if reaction==1
                z(1)=z(1)+1;
            elseif reaction==2
                z(1)=z(1)-1;
            elseif reaction==3
                z(2)=z(2)+1;
            elseif reaction==4
                z(2)=z(2)-1;
            elseif reaction==5
                z(5)=z(5)+1;
            elseif reaction==6
                z(5)=z(5)-1;
            elseif reaction==7
                z(4)=z(4)+1;
            elseif reaction==8
                z(4)=z(4)-1;
            elseif reaction==9
                z(3)=z(3)+1;
            elseif reaction==10
                z(3)=z(3)-1;
            elseif reaction==11
                z(1)=z(1)+1;
            else
                % sequestration removes one u1 and one u2
                z(3)=z(3)-1;
                z(4)=z(4)-1;
            end


            t=t+dt;

            % only saving trajectories if we need to plot them
            if plotpaths==1

                steps=steps+1;

                % only saving every 10 reactions so the plot isnt huge
                if mod(steps,10)==0
                    y1plot(end+1)=z(1)/Omega;
                    y2plot(end+1)=z(2)/Omega;
                end

            end

        end


        if plotpaths==1

            % add the final point too
            y1plot(end+1)=z(1)/Omega;
            y2plot(end+1)=z(2)/Omega;

            % paper uses blue for high y1 and red for high y2
            if z(1)>z(2)
                plot(y1plot,y2plot,'b','LineWidth',0.5)
            else
                plot(y1plot,y2plot,'r','LineWidth',0.5)
            end

        end


        %storing y1-y2 for probability plot. tells us how often each set occurs
        results(i)=z(1)-z(2);

    end

end
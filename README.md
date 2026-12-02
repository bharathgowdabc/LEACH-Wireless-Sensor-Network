```matlab
clear;
clc;
close all;

N = 100;
AREA = 100;
BS = [50 175];
E0 = 0.5;
K = 4000;
Eelec = 50e-9;
Efs = 10e-12;
Emp = 0.0013e-12;
EDA = 5e-9;
P = 0.05;
epoch = round(1/P);
d0 = sqrt(Efs/Emp);
RMAX = 5000;
R = 10;

protos = {'leach','direct'};
ms = zeros(2,R,3);
ALV = cell(2,1);
ERS = cell(2,1);

for p = 1:2
    ALV{p} = zeros(R,RMAX);
    ERS{p} = zeros(R,RMAX);

    for s = 1:R
        [f,h,l,alive,eres] = run_wsn(s,protos{p},N,AREA,BS,E0,K,Eelec,Efs,Emp,EDA,P,epoch,d0,RMAX);

        ms(p,s,:) = [f h l];
        ALV{p}(s,1:numel(alive)) = alive;
        ERS{p}(s,1:numel(eres)) = eres;
    end
end

for p = 1:2
    m = squeeze(ms(p,:,:));
    mu = mean(m,1);
    sd = std(m,0,1);

    fprintf('%-7s FND %.1f +/- %.1f | HND %.1f +/- %.1f | LND %.1f +/- %.1f\n', ...
        upper(protos{p}),mu(1),sd(1),mu(2),sd(2),mu(3),sd(3));
end

disp('Seed | FND D | FND L | HND D | HND L | LND D | LND L');

for s = 1:R
    fprintf('%4d | %5d | %5d | %5d | %5d | %5d | %5d\n',s, ...
        ms(2,s,1),ms(1,s,1),ms(2,s,2),ms(1,s,2),ms(2,s,3),ms(1,s,3));
end

r = 0:RMAX-1;

mL = mean(ALV{1},1);
sL = std(ALV{1},0,1);
mD = mean(ALV{2},1);

lastr = find(mL>0 | mD>0,1,'last');

figure;
hold on;
grid on;

fill([r(1:lastr) fliplr(r(1:lastr))], ...
     [mL(1:lastr)-sL(1:lastr) fliplr(mL(1:lastr)+sL(1:lastr))], ...
     'b','FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');

plot(r(1:lastr),mL(1:lastr),'b-','LineWidth',1.5);
plot(r(1:lastr),mD(1:lastr),'r--','LineWidth',1.5);

xlabel('Rounds');
ylabel('Number of alive nodes');
legend('LEACH','Direct transmission','Location','southwest');
ylim([0 105]);

figure;
hold on;
grid on;

plot(r(1:lastr),mean(ERS{1}(:,1:lastr),1),'b-','LineWidth',1.5);
plot(r(1:lastr),mean(ERS{2}(:,1:lastr),1),'r--','LineWidth',1.5);

xlabel('Rounds');
ylabel('Total residual energy (J)');
legend('LEACH','Direct transmission');

rng(1);

xy = AREA*rand(N,2);

figure;
hold on;
grid on;

plot(xy(:,1),xy(:,2),'bo','MarkerFaceColor','b','MarkerSize',4);
plot(BS(1),BS(2),'r^','MarkerFaceColor','r','MarkerSize',10);
plot([0 AREA AREA 0 0],[0 0 AREA AREA 0],'k:');

xlabel('x (m)');
ylabel('y (m)');
xlim([-5 105]);
ylim([-5 185]);
legend('Sensor node','Base station','Location','northeast');

function e = etx(k,d,Eelec,Efs,Emp,d0)

    e = k*Eelec + k*Efs*d.^2.*(d<d0) + k*Emp*d.^4.*(d>=d0);

end

function [fnd,hnd,lnd,alive,eres] = run_wsn(seed,proto,N,AREA,BS,E0,K,Eelec,Efs,Emp,EDA,P,epoch,d0,RMAX)

    rng(seed);

    xy = AREA*rand(N,2);
    E = E0*ones(N,1);
    dbs = sqrt(sum((xy-BS).^2,2));
    lastch = -1*ones(N,1);

    alive = zeros(1,RMAX);
    eres = zeros(1,RMAX);

    n = 0;

    for r = 0:RMAX-1

        a = E>0;

        n = n+1;
        alive(n) = sum(a);
        eres(n) = sum(E(a));

        if ~any(a)
            break;
        end

        if strcmp(proto,'direct')

            E(a) = E(a)-etx(K,dbs(a),Eelec,Efs,Emp,d0);
            E(E<0) = 0;

            continue;

        end

        elig = a & (lastch ~= floor(r/epoch));

        T = P/(1-P*mod(r,epoch));

        ch = elig & (rand(N,1)<T);

        if ~any(ch)

            E(a) = E(a)-etx(K,dbs(a),Eelec,Efs,Emp,d0);
            E(E<0) = 0;

            continue;

        end

        lastch(ch) = floor(r/epoch);

        idx = find(ch);
        mem = find(a & ~ch);

        D = zeros(numel(mem),numel(idx));

        for c = 1:numel(idx)

            D(:,c) = sqrt(sum((xy(mem,:)-xy(idx(c),:)).^2,2));

        end

        [dm,j] = min(D,[],2);

        E(mem) = E(mem)-etx(K,dm,Eelec,Efs,Emp,d0);

        for c = 1:numel(idx)

            nc = sum(j==c);

            E(idx(c)) = E(idx(c))-(nc*K*Eelec+(nc+1)*K*EDA+ ...
                etx(K,dbs(idx(c)),Eelec,Efs,Emp,d0));

        end

        E(E<0) = 0;

    end

    alive = alive(1:n);
    eres = eres(1:n);

    fnd = find(alive<N,1)-1;
    hnd = find(alive<=N/2,1)-1;

    z = find(alive==0,1);

    if isempty(z)
        lnd = n;
    else
        lnd = z-1;
    end

end
```

%% LEACH vs Direct Transmission in a 100 node WSN
% This program simulates LEACH and direct transmission and finds
% FND, HND and LND. It also plots alive nodes vs rounds.
% (needs MATLAB 2016b or above because functions are written at the end)
clear; clc; close all;      % clear old variables, command window and figures

%% Parameters (same as Table I in our report)
N     = 100;            % total number of sensor nodes
AREA  = 100;            % field size is 100 m x 100 m
BS    = [50 175];       % base station position (x,y) in meters, outside the field
E0    = 0.5;            % initial energy of each node in Joules
K     = 4000;           % packet size in bits
Eelec = 50e-9;          % energy used by electronics per bit (J/bit)
Efs   = 10e-12;         % free space amplifier energy (J/bit/m^2)
Emp   = 0.0013e-12;     % multipath amplifier energy (J/bit/m^4)
EDA   = 5e-9;           % data aggregation energy (J/bit/signal)
P     = 0.05;           % probability of becoming cluster head (5 percent)
epoch = round(1/P);     % one epoch = 1/P = 20 rounds
d0    = sqrt(Efs/Emp);  % crossover distance, comes out as 87.7 m
RMAX  = 5000;           % maximum rounds, so the loop does not run forever
R     = 10;             % number of runs, seeds 1 to 10

protos = {'leach','direct'};      % two protocols we compare
ms  = zeros(2,R,3);               % stores FND, HND, LND for each protocol and run
ALV = cell(2,1); ERS = cell(2,1); % stores alive nodes and residual energy
for p = 1:2                       % p=1 is LEACH, p=2 is direct
    ALV{p} = zeros(R,RMAX); ERS{p} = zeros(R,RMAX);
    for s = 1:R                   % run with seed 1 to 10
        [f,h,l,alive,eres] = run_wsn(s,protos{p},N,AREA,BS,E0,K,Eelec,Efs,Emp,EDA,P,epoch,d0,RMAX);
        ms(p,s,:) = [f h l];                 % save FND HND LND of this run
        ALV{p}(s,1:numel(alive)) = alive;    % save alive nodes of every round
        ERS{p}(s,1:numel(eres))  = eres;     % save residual energy of every round
    end
end

%% Mean and standard deviation (Eq. 7 in report)
for p = 1:2
    m  = squeeze(ms(p,:,:));            % make it R x 3 matrix
    mu = mean(m,1); sd = std(m,0,1);    % mean and sample standard deviation (R-1)
    fprintf('%-7s FND %.1f +/- %.1f | HND %.1f +/- %.1f | LND %.1f +/- %.1f\n', ...
        upper(protos{p}), mu(1),sd(1), mu(2),sd(2), mu(3),sd(3));
end

%% Per run table (Table IV, D = direct, L = LEACH)
disp('Seed | FND D | FND L | HND D | HND L | LND D | LND L');
for s = 1:R
    fprintf('%4d | %5d | %5d | %5d | %5d | %5d | %5d\n', s, ...
        ms(2,s,1),ms(1,s,1),ms(2,s,2),ms(1,s,2),ms(2,s,3),ms(1,s,3));
end

%% Plot 1: alive nodes vs rounds (Fig. 2)
r  = 0:RMAX-1;                                       % round numbers
mL = mean(ALV{1},1); sL = std(ALV{1},0,1); mD = mean(ALV{2},1);  % mean over 10 runs
lastr = find(mL>0 | mD>0, 1, 'last');                % last round where some node is alive
figure; hold on; grid on;
% shaded band = mean +/- 1 std of LEACH
fill([r(1:lastr) fliplr(r(1:lastr))], [mL(1:lastr)-sL(1:lastr) fliplr(mL(1:lastr)+sL(1:lastr))], ...
     'b','FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
plot(r(1:lastr), mL(1:lastr), 'b-',  'LineWidth',1.5);   % LEACH curve (blue)
plot(r(1:lastr), mD(1:lastr), 'r--', 'LineWidth',1.5);   % direct curve (red dashed)
xlabel('Rounds'); ylabel('Number of alive nodes');
legend('LEACH','Direct transmission','Location','southwest'); ylim([0 105]);

%% Plot 2: total residual energy vs rounds (Fig. 3)
figure; hold on; grid on;
plot(r(1:lastr), mean(ERS{1}(:,1:lastr),1), 'b-',  'LineWidth',1.5);
plot(r(1:lastr), mean(ERS{2}(:,1:lastr),1), 'r--', 'LineWidth',1.5);
xlabel('Rounds'); ylabel('Total residual energy (J)');
legend('LEACH','Direct transmission');

%% ---------------- local functions ----------------
% Energy to transmit k bits over distance d (Eq. 1)
% free space (d^2) if d < d0, otherwise multipath (d^4)
function e = etx(k,d,Eelec,Efs,Emp,d0)      % d can be a vector
    e = k*Eelec + k*Efs*d.^2 .* (d<d0) + k*Emp*d.^4 .* (d>=d0);
end

% Runs one complete simulation until all nodes are dead
% and returns FND, HND, LND and alive nodes / energy of every round
function [fnd,hnd,lnd,alive,eres] = run_wsn(seed,proto,N,AREA,BS,E0,K,Eelec,Efs,Emp,EDA,P,epoch,d0,RMAX)
    rng(seed);                              % fixed seed so result can be repeated
    xy  = AREA*rand(N,2);                   % random x,y position of nodes
    E   = E0*ones(N,1);                     % every node starts with 0.5 J
    dbs = sqrt(sum((xy-BS).^2,2));          % distance of each node from base station
    lastch = -1*ones(N,1);                  % epoch number in which the node was last CH
    alive = zeros(1,RMAX); eres = zeros(1,RMAX);
    n = 0;                                  % counts rounds stored
    for r = 0:RMAX-1
        a = E>0;                            % a = nodes which are still alive
        n = n+1; alive(n) = sum(a); eres(n) = sum(E(a));   % store data of this round
        if ~any(a), break; end              % stop if all nodes are dead
        if strcmp(proto,'direct')
            % direct transmission: every node sends straight to base station
            E(a) = E(a) - etx(K,dbs(a),Eelec,Efs,Emp,d0);
            E(E<0) = 0; continue;           % energy cannot go below zero
        end
        % ---- LEACH set-up phase ----
        elig = a & (lastch ~= floor(r/epoch));        % set G: alive and not CH in this epoch
        T  = P/(1-P*mod(r,epoch));                     % threshold, Eq. (8)
        ch = elig & (rand(N,1) < T);                   % node becomes CH if random number < T
        if ~any(ch)                                    % if no CH is selected in this round
            E(a) = E(a) - etx(K,dbs(a),Eelec,Efs,Emp,d0);   % all nodes send directly to BS
            E(E<0) = 0; continue;
        end
        lastch(ch) = floor(r/epoch);                   % remember these nodes were CH in this epoch
        idx = find(ch);  mem = find(a & ~ch);          % idx = CH nodes, mem = member nodes
        D = zeros(numel(mem),numel(idx));
        for c = 1:numel(idx)                           % distance of every member to every CH
            D(:,c) = sqrt(sum((xy(mem,:)-xy(idx(c),:)).^2,2));
        end
        [dm,j] = min(D,[],2);                          % each member joins its nearest CH
        % ---- LEACH steady state phase ----
        E(mem) = E(mem) - etx(K,dm,Eelec,Efs,Emp,d0);  % members send to CH, Eq. (9)
        for c = 1:numel(idx)
            nc = sum(j==c);                            % number of members in this cluster
            % CH receives from members + aggregates + sends one packet to BS, Eq. (10)
            E(idx(c)) = E(idx(c)) - (nc*K*Eelec + (nc+1)*K*EDA + etx(K,dbs(idx(c)),Eelec,Efs,Emp,d0));
        end
        E(E<0) = 0;
    end
    alive = alive(1:n); eres = eres(1:n);              % remove unused part of arrays
    % FND = first round where alive < N, HND = alive <= N/2, LND = alive == 0
    fnd = find(alive<N,1)-1;                           % -1 because rounds start from 0
    hnd = find(alive<=N/2,1)-1;
    z   = find(alive==0,1); if isempty(z), lnd = n; else, lnd = z-1; end
end

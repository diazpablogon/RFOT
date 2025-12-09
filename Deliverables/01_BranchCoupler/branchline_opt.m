clear; clc;

% Initial dimensions
wref = 2.01;
wh1  = 2.96;
wh2  = 4.34;
wr1  = 0.003;
wr2  = 1.55;
lh1  = 17.30;
lh2  = 17.40;
lr   = 16.30;

% Frequency range
f1 = 2.05;
f2 = 2.85;
f  = linspace(1,4,121);

% Specs
RLdesired  = 20;
ISOdesired = 25;

% Optimization variables
x0 = [wh1,wh2,wr1,wr2,lh1,lh2,lr];
lb = [0.15 0.15 0.15 0.15 5 5 5];
ub = [5    5    5    5    Inf Inf Inf];

options = optimoptions('lsqnonlin','Display','iter');

% Optimization
[xopt,~,~,output] = lsqnonlin( ...
    @(x) obj_branch(x,f,f1,f2,RLdesired,ISOdesired,wref), ...
    x0,lb,ub,options);

disp('--------------------------------------------');
disp('Optimized parameters:');
disp(xopt);
disp(output);
disp('--------------------------------------------');

% Evaluate optimal solution
[s11,s21,s31,s41] = microstripbranchlinecoupler( ...
    wref,xopt(1),xopt(2),xopt(3),xopt(4),xopt(5),xopt(6),xopt(7),f);

RL  = -20*log10(abs(s11));
DIR = -20*log10(abs(s21));
COU = -20*log10(abs(s31));
ISO = -20*log10(abs(s41));

inds = (f>=f1 & f<=f2);

RLmin    = min(RL(inds));
ISOmin   = min(ISO(inds));
maxDELTA = max(abs(DIR(inds) - COU(inds)));
cenDELTA = (DIR(inds)+COU(inds))/2;

fprintf('\nIn-band performance:\n');
fprintf('Minimum RL        = %.2f dB\n', RLmin);
fprintf('Minimum ISO       = %.2f dB\n', ISOmin);
fprintf('Delta (DIR-COU)   = %.2f dB\n\n', maxDELTA);

% Figures
figure(1); clf;

% RL & ISO
subplot(2,1,1)
plot(f,RL,'LineWidth',1.4); hold on;
plot(f,ISO,'LineWidth',1.4);

plot([f1 f1 f2 f2],RLdesired+[-10 0 0 -10],'k','LineWidth',1);
plot([f1 f1 f2 f2],ISOdesired+[-10 0 0 -10],'k','LineWidth',1);

axis([min(f) max(f) 0 40])
ylabel('(dB)')
legend('RL','ISO','Location','Best')
title('Return Loss & Isolation')

% DIR & COU
subplot(2,1,2)
plot(f,DIR,'LineWidth',1.4); hold on;
plot(f,COU,'LineWidth',1.4);

plot(f(inds),cenDELTA + maxDELTA/2,'k','LineWidth',1);
plot(f(inds),cenDELTA - maxDELTA/2,'k','LineWidth',1);

axis([min(f) max(f) 2 9])
xlabel('Frequency (GHz)')
ylabel('(dB)')
title(['\Delta = ' num2str(maxDELTA,'%.3f') ' dB'])
legend('DIR','COU','Location','Best');

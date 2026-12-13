clear; clc; close all;

%% TWO-HEATER TEMPERATURE CONTROL - MAIN ANALYSIS
% Runs the nonlinear model, linear analysis, state-feedback design,
% observer design, and LQR comparison. See the repository README for use.

%% Parameters
P.Ta=296.15; P.C=0.004*500; P.A=1e-3; P.As=2e-4;
P.U=10; P.Us=10; P.eps=0.9; P.sig=5.67e-8; P.a1=0.0100; P.a2=0.0075;

f=@(x,u,Tamb)[ ...
    (P.U*P.A*(Tamb-x(1))+P.eps*P.sig*P.A*(Tamb^4-x(1)^4) ...
    +P.Us*P.As*(x(2)-x(1))+P.eps*P.sig*P.As*(x(2)^4-x(1)^4)+P.a1*u(1))/P.C;
    (P.U*P.A*(Tamb-x(2))+P.eps*P.sig*P.A*(Tamb^4-x(2)^4) ...
    +P.Us*P.As*(x(1)-x(2))+P.eps*P.sig*P.As*(x(1)^4-x(2)^4)+P.a2*u(2))/P.C ];

%% Equilibrium point: calculate Q0 from the target temperatures
xo=[50;45]+273.15;
f0=f(xo,[0;0],P.Ta);              % Net heat loss without heater input / C
uo=-P.C*f0./[P.a1;P.a2];          % Required Q for Ṫ=0
disp(uo')                         % Expected: 45.07  44.47
disp(norm(f(xo,uo,P.Ta)))         % Should be approximately zero

%% Linearization (analytical)
r=4*P.eps*P.sig;
a11=-(P.U*P.A+P.Us*P.As+r*(P.A+P.As)*xo(1)^3);
a22=-(P.U*P.A+P.Us*P.As+r*(P.A+P.As)*xo(2)^3);
a12= P.Us*P.As+r*P.As*xo(2)^3;
a21= P.Us*P.As+r*P.As*xo(1)^3;
Am=[a11 a12; a21 a22]/P.C;
Bm=diag([P.a1 P.a2])/P.C;
Cm=eye(2); Dm=zeros(2);

%% Numerical Jacobian verification
h=1e-4; J=zeros(2);
for j=1:2
    d=zeros(2,1); d(j)=h;
    J(:,j)=(f(xo+d,uo,P.Ta)-f(xo-d,uo,P.Ta))/(2*h);
end
disp(Am); disp(J)                 % They should be the same

%% Eigenvalues, time constants, and DC gain
[V,D]=eig(Am); lam=diag(D);
disp(lam'); disp(-1./lam')        % tau approximately 85 and 120 s
disp(-Am\Bm)                      % DC gain (K/%)

%% Linear vs. nonlinear model comparison
sys=ss(Am,Bm,Cm,Dm);
t=0:1:600;
[yl,~]=lsim(sys,[10*ones(size(t));zeros(size(t))]',t);
[~,xn]=ode45(@(t,x)f(x,uo+[10;0],P.Ta),t,xo);
plot(t,yl(:,1),'--',t,xn(:,1)-xo(1)); legend('Linear','NL'); grid on


%% =========================================================
% CONTROLLABILITY AND OBSERVABILITY ANALYSIS
% =========================================================
% Am and Bm must be defined in Step 3.
cases_u = {'Q1,Q2',Bm; 'Q1 only',Bm(:,1); 'Q2 only',Bm(:,2)};
cases_y = {'T1,T2',eye(2); 'T1 only',[1 0]; 'T2 only',[0 1]};

%% Controllability Analysis
fprintf('\nCONTROLLABILITY ANALYSIS\n');

[V,~]=eig(Am); W=inv(V);

for i=1:3
    B=cases_u{i,2}; Wc=ctrb(Am,B);
    fprintf('\nActuator Configuration: %s\n', cases_u{i,1});
    fprintf('Controllability Rank: %d\n', rank(Wc));
    fprintf('Singular Values: [%g %g]\n', svd(Wc));
    fprintf('Condition Number: %.1f\n', cond(Wc));
    fprintf('PBH Values: [%g %g]\n', norm(W(1,:)*B), norm(W(2,:)*B));
end

%% Observability Analysis
fprintf('\nOBSERVABILITY ANALYSIS\n');

for i=1:3
    Cm_=cases_y{i,2}; Wo=obsv(Am,Cm_);
    fprintf('\nSensor Configuration: %s\n', cases_y{i,1});
    fprintf('Observability Rank: %d\n', rank(Wo));
    fprintf('Singular Values: [%g %g]\n', svd(Wo));
    fprintf('Condition Number: %.1f\n', cond(Wo));
    fprintf('PBH Values: [%g %g]\n', norm(Cm_*V(:,1)), norm(Cm_*V(:,2)));
end

%% Hankel Singular Values
fprintf('\nHANKEL SINGULAR VALUES\n');

for i=1:3
    for j=1:3
        h=hsvd(ss(Am,cases_u{i,2},cases_y{j,2},0));
        fprintf('\nActuator: %s | Sensor: %s\n', cases_u{i,1}, cases_y{j,1});
        fprintf('Hankel Singular Values: %s\n', mat2str(h',4));
    end
end

%% Observer Gain Calculation (Only T1 is Measured)
fprintf('\nOBSERVER GAIN CALCULATION\n');
fprintf('Measured Output: T1 only\n');

C1=[1 0];

for p=[-0.03 -0.04; -0.05 -0.06; -0.10 -0.12]'
    L=place(Am',C1',p)';
    fprintf('\nObserver Poles: [%g %g]\n', p(1), p(2));
    fprintf('Observer Gain Matrix (L):\n');
    disp(L');
end


%% =========================================================
% STATE FEEDBACK DESIGN WITH INTEGRAL ACTION
% =========================================================
%% Time-Domain Specifications and Pole Selection
% Settling time (2%) <= 80 seconds
% Maximum overshoot <= 5%

zeta=0.8; sigma=0.05;
wn=sigma/zeta;
wd=wn*sqrt(1-zeta^2);

pd=[-sigma+1j*wd; -sigma-1j*wd; -0.06; -0.07];

%% Augmented System with Integral Action
Aa=[Am zeros(2); -Cm zeros(2)];
Ba=[Bm; zeros(2)];

fprintf('STEP 5 - STATE FEEDBACK DESIGN\n');

fprintf('\nAugmented System Controllability Rank: %d\n', rank(ctrb(Aa,Ba)));
fprintf('Integral Action Condition Rank: %d\n', rank([Am Bm; -Cm zeros(2)]));

%% State Feedback Gain Calculation
K=place(Aa,Ba,pd);

Kx=K(:,1:2);
Ki=K(:,3:4);

Acl=Aa-Ba*K;

fprintf('\nState Feedback Gain Matrix (K):\n');
disp(K);

fprintf('Closed-Loop Poles:\n');
disp(eig(Acl));

%% Linear Closed-Loop Reference Tracking
Bcl=[zeros(2); eye(2)];
Ccl=[Cm zeros(2)];

sys_cl=ss(Acl,Bcl,Ccl,zeros(2));
sys_u=ss(Acl,Bcl,-K,zeros(2));

t=0:0.5:600;

S=stepinfo(sys_cl,'SettlingTimeThreshold',0.02);

fprintf('\nLinear Closed-Loop Performance\n');
fprintf('T1 Settling Time: %.1f seconds\n',S(1,1).SettlingTime);
fprintf('T1 Overshoot: %.2f %%\n',S(1,1).Overshoot);
fprintf('T2 Settling Time: %.1f seconds\n',S(2,2).SettlingTime);
fprintf('T2 Overshoot: %.2f %%\n',S(2,2).Overshoot);

[y,~]=step(sys_cl,t);
[du,~]=step(sys_u,t);

fprintf('\nCross-Coupling Effects:\n');
fprintf('r1 to y2: %.3f K\n',max(abs(y(:,2,1))));
fprintf('r2 to y1: %.3f K\n',max(abs(y(:,1,2))));

fprintf('\nPeak Heater Input Deviation for 5 K Step:\n');
fprintf('Q1: %.1f %%\n',5*max(abs(du(:,1,1))));
fprintf('Q2: %.1f %%\n',5*max(abs(du(:,2,2))));

figure('Name','Step 5 - Linear Closed-Loop Response');

subplot(1,2,1);
step(sys_cl,t);
grid on;
title('Reference to Output Response');

subplot(1,2,2);
step(sys_u,t);
grid on;
title('Reference to Heater Input Response');

%% Nonlinear Reference Tracking
Tfun=@(t)P.Ta;
G0=-(Am\Bm);
Nff=inv(G0);

% T1 increases by 5 K at t=50 s.
% T2 decreases by 3 K at t=400 s.

rA=@(t)[5*(t>=50); -3*(t>=400)];

[tA,XA,UA]=simnl(f,xo,uo,Kx,Ki,rA,Tfun,800,true,0,Nff,P);

figure('Name','Step 5 - Nonlinear Reference Tracking');

subplot(2,1,1);
plot(tA,XA(:,1)-273.15,'b',tA,XA(:,2)-273.15,'r','LineWidth',1.4);
hold on;
plot(tA,50+arrayfun(@(s)rA(s)'*[1;0],tA),'b--', ...
     tA,45+arrayfun(@(s)rA(s)'*[0;1],tA),'r--');
grid on;
ylabel('Temperature (degC)');
legend('T1','T2','r1','r2','Location','best');
title('Nonlinear Reference Tracking');

subplot(2,1,2);
plot(tA,UA(:,1),'b',tA,UA(:,2),'r','LineWidth',1.4);
hold on;
yline(100,'k:');
yline(0,'k:');
grid on;
ylabel('Heater Input (%)');
xlabel('Time (s)');
legend('Q1','Q2');

%% Disturbance Rejection
% Ambient temperature increases by 5 K at t=100 s.
TfunD=@(t)P.Ta+5*(t>=100);

[tB,XB,UB]=simnl(f,xo,uo,Kx,Ki,@(t)[0;0],TfunD,800,true,0,Nff,P);

fprintf('\nDisturbance Rejection Results\n');
fprintf('Maximum T1 Deviation: %.3f K\n',max(abs(XB(:,1)-xo(1))));
fprintf('Maximum T2 Deviation: %.3f K\n',max(abs(XB(:,2)-xo(2))));
fprintf('Final Tracking Error: %.4f K\n',norm(XB(end,:)'-xo));

figure('Name','Step 5 - Disturbance Rejection');

plot(tB,XB(:,1)-xo(1),'b', ...
     tB,XB(:,2)-xo(2),'r','LineWidth',1.4);
grid on;
xlabel('Time (s)');
ylabel('Temperature Deviation (K)');
legend('T1','T2');
title('Ambient Temperature Disturbance Rejection');


%% =========================================================
% FULL-ORDER OBSERVER AND STATE FEEDBACK
% =========================================================

% Variables from Steps 3 and 5 are required.

if ~exist('Kx','var') || ~exist('Ki','var') || ...
        ~exist('Am','var') || ~exist('Bm','var') || ~exist('f','var')
    error('Please run Steps 3 and 5 first.');
end

close all;

%% Observer Model with Sensor Delay

% Measured output: delayed sensor temperatures
% Unmeasured states: actual temperatures and ambient disturbance
% State vector: z = [dx; dxs; d]

tau=20;
I2=eye(2);

bd=(P.U*P.A+4*P.eps*P.sig*P.A*P.Ta^3)/P.C;

Ao=[Am,      zeros(2), bd*ones(2,1);
    I2/tau, -I2/tau,   zeros(2,1);
    zeros(1,5)];

Bo=[Bm; zeros(3,2)];
Co=[zeros(2) I2 zeros(2,1)];

fprintf('\n========================================\n');
fprintf('FULL-ORDER OBSERVER\n');
fprintf('========================================\n');

fprintf('\nOBSERVER MODEL\n');
fprintf('Observability Rank: %d (n = 5)\n',rank(obsv(Ao,Co)));

%% Observer Gain Calculation

% Observer poles are selected faster than the dominant
% closed-loop poles of Step 5.

po=[-0.15 -0.16 -0.17 -0.18 -0.19];

Lo=place(Ao',Co',po)';

fprintf('\nOBSERVER GAIN MATRIX (L)\n');
disp(Lo);

fprintf('Observer Poles:\n');
disp(eig(Ao-Lo*Co)');

%% Reference Tracking with Observer

rA=@(t)[5*(t>=50); -3*(t>=400)];

% Initial estimation error: T1 = +3 K, T2 = -3 K
zh0=[3; -3; 0; 0; 0];

[tA,XA,XHA,UA]=simobs(f,xo,uo,Kx,Ki,Ao,Bo,Co,Lo,tau, ...
    rA,@(t)P.Ta,800,0,zh0);

eA=XHA-XA;

idx=find(max(abs(eA),[],2)>0.05,1,'last');

fprintf('\nOBSERVER TRACKING RESULTS\n');
fprintf('Estimation error falls below 0.05 K after %.1f seconds.\n',tA(idx+1));

figure('Name','Step 6 - Observer-Based Reference Tracking');

subplot(2,1,1);
plot(tA,XA(:,1)-273.15,'b',tA,XA(:,2)-273.15,'r','LineWidth',1.4);
hold on;
plot(tA,XHA(:,1)-273.15,'b--',tA,XHA(:,2)-273.15,'r--','LineWidth',1.1);
grid on;
ylabel('Temperature (degC)');
legend('T1','T2','Estimated T1','Estimated T2','Location','best');
title('Observer-Based Reference Tracking');

subplot(2,1,2);
plot(tA,eA(:,1),'b',tA,eA(:,2),'r','LineWidth',1.3);
grid on;
xlabel('Time (s)');
ylabel('Estimation Error (K)');
legend('T1','T2');

%% Disturbance Rejection with Observer

% Ambient temperature disturbance: +5 K at t = 100 s

[tB,XB,XHB,~]=simobs(f,xo,uo,Kx,Ki,Ao,Bo,Co,Lo,tau, ...
    @(t)[0;0],@(t)P.Ta+5*(t>=100),800,0,zeros(5,1));

fprintf('\nDISTURBANCE REJECTION RESULTS\n');
fprintf('Maximum T1 Deviation: %.3f K\n',max(abs(XB(:,1)-xo(1))));
fprintf('Maximum T2 Deviation: %.3f K\n',max(abs(XB(:,2)-xo(2))));
fprintf('Final Tracking Error: %.4f K\n',norm(XB(end,:)'-xo));

figure('Name','Step 6 - Disturbance Rejection');

plot(tB,XB(:,1)-xo(1),'b',tB,XB(:,2)-xo(2),'r','LineWidth',1.4);
grid on;
xlabel('Time (s)');
ylabel('Temperature Deviation (K)');
legend('T1','T2');
title('Ambient Temperature Disturbance Rejection');

%% Observer Performance Under Measurement Noise

% Measurement noise standard deviation: 0.1 K
% Medium-speed observer is used.

sn=0.1;

[tN,XN,XHN,UN,Yideal,Ynoisy]=simobs(f,xo,uo,Kx,Ki,Ao,Bo,Co,Lo,tau, ...
    rA,@(t)P.Ta,800,sn,zh0);

eN=XHN-XN;

m=tN>100;

fprintf('\n6.5 OBSERVER PERFORMANCE UNDER MEASUREMENT NOISE\n');
fprintf('Measurement Noise Standard Deviation: %.2f K\n',sn);
fprintf('Estimation RMS Error: %.4f K\n',sqrt(mean(eN(m,:).^2,'all')));
fprintf('Heater Input Standard Deviation: %.2f %%\n',mean(std(UN(m,:))));

%% Ideal and Noisy Sensor Signal Comparison

% T1 sensor signal is displayed around the first reference change.

figure('Name','Step 6 - Ideal vs Noisy Sensor Signal');

plot(tN,Yideal(:,1)+xo(1)-273.15,'b--','LineWidth',1.5);
hold on;
plot(tN,Ynoisy(:,1)+xo(1)-273.15, ...
    'Color',[0.90 0.55 0.20],'LineWidth',1.0);

xlim([45 80]);
grid on;
xlabel('Time (s)');
ylabel('Temperature (degC)');
title('Ideal vs. Noisy Sensor Signal');
legend('Ideal Signal','Noisy Sensor Reading','Location','best');


%% =========================================================
% LQR CONTROLLER DESIGN
% =========================================================

fprintf('\n========================================\n');
fprintf('STEP 8 - LQR CONTROLLER DESIGN (REPORT SECTION 7)\n');
fprintf('========================================\n');

%% Weighting Matrices

Q=diag([10 10 1 1]);
R=eye(2);

fprintf('\nWEIGHTING MATRICES\n');

disp('Q Matrix:');
disp(Q);

disp('R Matrix:');
disp(R);

%% Algebraic Riccati Equation and LQR Gain

% LQR gain is calculated for the augmented system.

[K_LQR,S_LQR,poles_LQR]=lqr(Aa,Ba,Q,R);

fprintf('\nLQR GAIN MATRIX\n');
disp(K_LQR);

fprintf('Solution of Algebraic Riccati Equation (S):\n');
disp(S_LQR);

% Check the Algebraic Riccati Equation residual

ARE_residual=Aa'*S_LQR+S_LQR*Aa ...
    -S_LQR*Ba*(R\(Ba'*S_LQR))+Q;

fprintf('ARE Residual Norm: %.3e\n',norm(ARE_residual));

fprintf('\nLQR Closed-Loop Poles:\n');
disp(poles_LQR);

%% Closed-Loop System Comparison

% Pole placement controller from Step 5

Acl_PP=Aa-Ba*K;

% LQR controller

Acl_LQR=Aa-Ba*K_LQR;

Bcl=[zeros(2);eye(2)];
Ccl=[Cm zeros(2)];
Dcl=zeros(2);

sys_PP=ss(Acl_PP,Bcl,Ccl,Dcl);
sys_LQR=ss(Acl_LQR,Bcl,Ccl,Dcl);

fprintf('\nCLOSED-LOOP POLE COMPARISON\n');

fprintf('Pole Placement Poles:\n');
disp(eig(Acl_PP));

fprintf('LQR Poles:\n');
disp(eig(Acl_LQR));

%% Time Response Comparison

t=0:0.5:600;

[y_PP,~]=step(sys_PP,t);
[y_LQR,~]=step(sys_LQR,t);

% Performance information for each reference channel

S_PP_1=stepinfo(sys_PP(1,1),'SettlingTimeThreshold',0.02);
S_PP_2=stepinfo(sys_PP(2,2),'SettlingTimeThreshold',0.02);

S_LQR_1=stepinfo(sys_LQR(1,1),'SettlingTimeThreshold',0.02);
S_LQR_2=stepinfo(sys_LQR(2,2),'SettlingTimeThreshold',0.02);

fprintf('\nPOLE PLACEMENT PERFORMANCE\n');
fprintf('T1 Settling Time: %.2f s\n',S_PP_1.SettlingTime);
fprintf('T1 Overshoot: %.2f %%\n',S_PP_1.Overshoot);
fprintf('T2 Settling Time: %.2f s\n',S_PP_2.SettlingTime);
fprintf('T2 Overshoot: %.2f %%\n',S_PP_2.Overshoot);

fprintf('\nLQR PERFORMANCE\n');
fprintf('T1 Settling Time: %.2f s\n',S_LQR_1.SettlingTime);
fprintf('T1 Overshoot: %.2f %%\n',S_LQR_1.Overshoot);
fprintf('T2 Settling Time: %.2f s\n',S_LQR_2.SettlingTime);
fprintf('T2 Overshoot: %.2f %%\n',S_LQR_2.Overshoot);

%% Response Graphs

figure('Name','Step 8 - LQR vs Pole Placement');

subplot(2,1,1);

plot(t,y_PP(:,1,1),'b--', ...
     t,y_LQR(:,1,1),'b','LineWidth',1.3);

hold on;

plot(t,y_PP(:,2,2),'r--', ...
     t,y_LQR(:,2,2),'r','LineWidth',1.3);

grid on;
xlabel('Time (s)');
ylabel('Temperature Deviation (K)');
title('LQR vs Pole Placement - Reference Tracking');

legend('T1 Pole Placement','T1 LQR', ...
       'T2 Pole Placement','T2 LQR','Location','best');

subplot(2,1,2);

plot(t,y_PP(:,2,1),'b--', ...
     t,y_LQR(:,2,1),'b','LineWidth',1.3);

hold on;

plot(t,y_PP(:,1,2),'r--', ...
     t,y_LQR(:,1,2),'r','LineWidth',1.3);

grid on;
xlabel('Time (s)');
ylabel('Cross-Coupling (K)');
title('Cross-Coupling Comparison');

legend('r1 to T2 - Pole Placement','r1 to T2 - LQR', ...
       'r2 to T1 - Pole Placement','r2 to T1 - LQR', ...
       'Location','best');

%% =========================================================
% LOCAL FUNCTIONS
% =========================================================

function [t,X,U]=simnl(f,xo,uo,Kx,Ki,rfun,Tfun,tend,aw,ff,Nff,P)

dt=0.25;
n=round(tend/dt);
t=(0:n)*dt;

x=xo;
xi=[0;0];
Kaw=0.05;

X=zeros(n+1,2);
U=zeros(n+1,2);

for k=1:n+1

    r=rfun(t(k));
    dx=x-xo;

    uc=uo-Kx*dx-Ki*xi+ff*(Nff+Kx)*r;
    us=min(max(uc,0),100);

    X(k,:)=x';
    U(k,:)=us';

    xid=r-dx;

    if aw
        xid=xid+(-Ki)\(Kaw*(us-uc));
    end

    Ta=Tfun(t(k));

    k1=f(x,us,Ta);
    k2=f(x+dt/2*k1,us,Ta);
    k3=f(x+dt/2*k2,us,Ta);
    k4=f(x+dt*k3,us,Ta);

    x=x+dt/6*(k1+2*k2+2*k3+k4);
    xi=xi+dt*xid;

end
end

function [t,X,XH,U,Yideal,Ynoisy]=simobs(f,xo,uo,Kx,Ki,Ao,Bo,Co,Lo,tau, ...
    rfun,Tfun,tend,sn,zh)

dt=0.25;
n=round(tend/dt);
t=(0:n)'*dt;

x=xo;
xs=xo;
xi=[0;0];

rng(1);

X=zeros(n+1,2);
XH=zeros(n+1,2);
U=zeros(n+1,2);
Yideal=zeros(n+1,2);
Ynoisy=zeros(n+1,2);

for k=1:n+1

    r=rfun(t(k));
    Ta=Tfun(t(k));

    % Delayed and noisy sensor measurement
    ym=xs-xo+sn*randn(2,1);

    Yideal(k,:)=(xs-xo)';
    Ynoisy(k,:)=ym';

    dxh=zh(1:2);

    uc=uo-Kx*dxh-Ki*xi;
    us=min(max(uc,0),100);

    X(k,:)=x';
    XH(k,:)=(dxh+xo)';
    U(k,:)=us';

    % Nonlinear plant
    k1=f(x,us,Ta);
    k2=f(x+dt/2*k1,us,Ta);
    k3=f(x+dt/2*k2,us,Ta);
    k4=f(x+dt*k3,us,Ta);

    xn=x+dt/6*(k1+2*k2+2*k3+k4);

    % Sensor dynamics
    xs=xs+dt*(x-xs)/tau;

    % Full-order observer
    zh=zh+dt*(Ao*zh+Bo*(us-uo)+Lo*(ym-Co*zh));

    % Integral action
    xi=xi+dt*(r-dxh);

    x=xn;

end
end

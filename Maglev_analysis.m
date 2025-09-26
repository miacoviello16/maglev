echo on

clear
close all

imax=.937 % max current (amps)

% Load and clean data
T = readtable("Coupling_Constant_Data_2.csv");
T = rmmissing(T, 'DataVariables', {'A', 'N', 'm'});

% Extract variables
A = T.A;
N = T.N;
m = T.m;

% Combine inputs: [A, m]
xdata = [A, m];

% Define the model function with C and D as parameters
model = @(params, xdata) params(1) * xdata(:,1).^params(2) ./ (xdata(:,2).^params(3));
% params(1) = C, params(2) = D, params(3) = E

% Initial guess: [C0, D0, E0]
params0 = [1, .5, 2];

% Fit parameters using lsqcurvefit
params_fit = lsqcurvefit(model, params0, xdata, N);

% Extract fitted parameters
C_fit = params_fit(1);
D_fit = params_fit(2);
E_fit = params_fit(3);


% Evaluate the fitted model
N_fit = model(params_fit, xdata);

% Plot results
figure
scatter3(m, A, N, 'cy', 'filled')  % Original data
hold on
scatter3(m, A, N_fit, 'o')        % Fitted data
xlabel('Distance (m)')
ylabel('Current (A)')
zlabel('Force (N)')
legend('Original Data', 'Fitted Model')
title(['Fitted C = ', num2str(C_fit), ', D = ', num2str(D_fit), ',E = ', num2str(E_fit)])
grid on

xdata2=T.x_/100;

pwm_model= @(k,xdata2) xdata2.^k.*imax;

% initial guess for PWM to current
k0=2;

pwm_fit=lsqcurvefit(pwm_model,k0,xdata2,A);

b=pwm_fit;

fitted_pwm=pwm_model(b,xdata2);

figure
scatter(T.x_,A,'filled','cy')
hold on
scatter(T.x_,fitted_pwm,'o','r')
title(['Fitted k = ', num2str(b)])
legend('Original Data', 'Fitted Model')
hold off

%% Define constants and parameters

measured_mass=1.1; % measured in grams
m=measured_mass/1000; %converts to standard unit (kg)
g=9.81; % standard gravity in SI units (m/s^2)
L=.136; % distance from the top of the ball to the bottom of the magnet (m)

% Below are the fitted parameters for U=C*(i^k)/(x^l)
c=C_fit;
k=D_fit;
l=E_fit;

eq_distance=110; %in mm
x0=eq_distance/1000; %convert equilibrium distance to standard units (m)
x_init=.093-x0;
i0=(m*g/c*(L-x0)^l)^(1/k);
pwm0=(i0/imax)^(1/b);

%% Define the A, B and C matrices

A=[0 1;

    c*l/m*imax^k*pwm0^(k*b)/((L-x0)^(l+1)) 0];

B=[0;

    ((c*imax^k)/(m*(L-x0)^l))*k*b*pwm0^(k*b-1)];

C=[1 0];

D=0;

sys=ss(A,B,C,D); % No D matrix

%% Peform Controlability and Observability Studies

% look at the Eigenvalues of A

eigen_values=eigs(A);

Qc=[B A*B]; % Compose the Qc Matrix

[U S V]=svd(Qc);
r=rank(Qc);

for n=1:r
    Uc(:,n)=U(:,n);
end

s1=size(Qc,2);
for o=1:(s1-r)
    Uuc(:,o)=U(:,r+o);
end


% define controllable state matrix Ac as
Ac=Uc'*A*Uc;

% define contrallable input matrix Bc as

Bc=Uc'*B;

Qc_mod=[Bc, Ac*Bc];
%% Simulate the system

%pol=pole(sys)

% feedback via pole placement
%p=[-200,-150];
%K=place(A,B,p);

%feedback via lqr

% reference controller with equally weighted penalities
q_lqr=[1 0;
    0 1];

r_lqr=1;



K=lqr(A,B,q_lqr,r_lqr);

Acl=A-B*K;
syscl=ss(Acl,B,C,D);

t=0:.001:10;
[y,t,x]=initial(syscl,[x_init;0],t);

q_lqr2=[250 0
    0 10000];

r_lqr2=100; % seems that lowering the penalty on dpwm actually decreases the max speed (all else equal), which is counter-intuitive as allowing for higher dpwm should allow for more current to pass through the electromagnet

K2=lqr(A,B,q_lqr2,r_lqr2);

Acl2=A-B*K2;
syscl2=ss(Acl2,B,C,D);

[y2,t,x2]=initial(syscl2,[x_init;0],t);



figure(position=[0,0,1200,1200])
plot(t,x(:,1))
hold on
plot(t,x(:,2))
hold on
plot(t,x2(:,1),"--")
hold on
plot(t,x2(:,2),"--")

hold off
legend("x1 system 1","x2 system 1","x1 system 2","x2 system 2")
title("Modelled Response to Initial Conditions")
xlabel("time (s)")
ylabel("x1 in m, x2 in m/s")


%% Checks
pwm_output=(i0/imax)^(1/b)*100;
u=-K*[L-x0;0];
mass_lift=u/-g*1000; %mass lift should be equal to the mass of the object m

check=(c*i0^k)/(L-x0)^l==m*g;

%% System Analysis

%figure
subplot(2,1,1)
bode(syscl)
title('closed loop system 1')
subplot(2,1,2)
bode(syscl2)
title('closed loop system 2')
grid on


p_cl=pole(syscl)
z_cl=zero(syscl)

p_ol=pole(sys)
z_ol=zero(sys)

step(sys)

syscl3=feedback(sys,1)
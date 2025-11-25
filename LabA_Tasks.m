g   = 9.8;
b_f = 0;
m_b = 0.381;
l_b = 0.112;
I_b = 0.00616;
m_w = 0.036;
l_w = 0.021;
I_w = 0.00000746;
R_m = 4.4;
L_m = 0;
b_m = 0;
K_e = 0.444;
K_t = 0.470;

%{ 
%% Task 3.1.1

m_w * xacc_w = F_t + F_x <--> xacc_w = (F_t + F_x) / (m_w)
m_w * yacc_w = N - m_w*g - F_y = 0
I_w * angacc_w = T_m - T_f - l_w*F_t <--> angacc_w (T_m - T_f - l_w*F_t) / I_w
%}

%{
%% Task 3.1.2

m_b * xacc_b = F_x
m_b * yacc_b = F_y - m_b*g
I_b * angacc_b = T_f - T_m + F_y*l_b*sin(anddis_b) - F_x*l_b*cos(anddis_b)
%}

%{ 
%% Task 3.1.3

Using following equations we will rewrite the equations from the previous
tasks:

 angacc_w = xacc_w / l_w

&

 xpos_b = xpos_w + l_b*sin(θb)
 xvel_b = xvel_w + andvel_b*l_b*cos(angdis_b)
 xacc_b = xacc_w + angacc_b*l_b*cos(angdis_b) − ang_vel_b^2 * l_b*sin(angdis_b)
 ypos_b = yvel_w + l_b*cos(angdis_b)
 yvel_b = -angvel_b*l_b*sin(angdis_b)
 yacc_b = −angacc_b*l_b*sin(angdis_b) − andvel_b^2 * l_b*cos(angdis_b)

we get:

 angacc_b = (m_b*l_b*(g*sin(angdis_b) - xacc_w*cos(angdis_b)) - T_m + T_f) /
(I_b + m_b*l_b^2)

&

 xacc_w = (m_b*l_b*l_w(-angacc_b*cos(angdis_b) + angvel_b^2 * sin(angdis_b))
- T_f + T_m) / (I_w/l_w + l_w*m_b + l_w*m_w)
%}

%{
%% Task 3.1.4

 T_m = (K_t/R_m)*v_m - (K_e*K_t/R_m)*(xvel_w/l_w - angvel_b)
%}

%{
%% Task 3.1.5

J_b = I_b + m_b * l_b^2;
M = I_w/l_w + l_w*m_b + l_w*m_w;

ddtheta_b
  = (m_b * l_b * g * sin(theta_b) 
    - (m_b^2 * l_b^2 * l_w / M) * cos(theta_b) * sin(theta_b) * dtheta_b^2 
    + (m_b*l_b*cos(theta_b)/M) + 1 * ( (b_f + (K_e*K_t / R_m)) 
    * (dx_w / l_w - dtheta_b) - (K_t / R_m) * v_m )) 
    / (J_b - (m_b^2 * l_b^2 * l_w * cos(theta_b)^2) / M)

&

ddx_w = ...
    ( ( - (m_b^2 * l_b^2 * l_w * g * cos(theta_b) * sin(theta_b)) / J_b ...
    + m_b * l_b * l_w * dtheta_b^2 * sin(theta_b) ...
    + ( 1 + (m_b * l_b * l_w * cos(theta_b)) / J_b ) * ...
    ( (K_t/R_m)*v_m - ( (K_e*K_t)/R_m ) * (dx_w/l_w - dtheta_b) ...
    - b_f * (dx_w/l_w - dtheta_b) ) ) ) / 
    ( M - (m_b^2 * l_b^2 * l_w * cos(theta_b)^2) / J_b );

%% IN REPORT WRITE AS IN THE EOM PDF

%% Task 3.2.1 

We pick the point: 
angdis_b = 0, 
angvel_b = 0, 
xvel_w = 0, 
v_m = 0

This corresponds to the segway standing upright and not moving, 
we will be able to stabilize the system around this point using control
design.

%}

%% Task 3.3.1

syms ddtheta_b ddx_w 
syms x_w dx_w theta_b dtheta_b
syms v_m d

T_m = (K_t/R_m)*v_m - (K_e*K_t/R_m)*(dx_w/l_w - dtheta_b);
T_f = b_f*(dx_w/l_w - dtheta_b);

eq_top = (I_w/l_w + l_w*m_b + l_w*m_w)*ddx_w + m_b*l_b*l_w*ddtheta_b*cos(theta_b) == m_b*l_b*l_w*dtheta_b^2*sin(theta_b) - T_f + T_m;

eq_bottom = (I_b + m_b*l_b^2)*ddtheta_b + m_b*l_b*ddx_w*cos(theta_b) == m_b*l_b*g*sin(theta_b) - T_m + T_f;

% top
gamma_11 = I_w/l_w + l_w*m_b + l_w*m_w;
gamma_12 = m_b*l_b*l_w;

alpha_11 = 0;
alpha_12 = -(K_e*K_t) / (R_m*l_w);
alpha_13 = 0;
alpha_14 = (K_e*K_t) / (R_m);
beta_11 = K_t/R_m;

% bottom
gamma_21 = m_b*l_b;
gamma_22 = (I_b + m_b*l_b^2);

alpha_21 = 0;
alpha_22 = (K_e*K_t) / (R_m*l_w);
alpha_23 = m_b*l_b*g;
alpha_24 = -(K_e*K_t) / (R_m);
beta_21 = -(K_t)/(R_m);

% matrices

gamma = [gamma_11, gamma_12;
        gamma_21, gamma_22];

alpha = [alpha_11, alpha_12, alpha_13, alpha_14;
        alpha_21, alpha_22, alpha_23, alpha_24];

beta = [beta_11; beta_21];

A_prime = gamma \ alpha;
A = zeros(4, 4);
A(2,:) = A_prime(1,:);
A(4,:) = A_prime(2,:);
A(1,2) = 1;
A(3,4) = 1;

B_prime = gamma \ beta;
B = zeros(4,1);
B(2,:) = B_prime(1,:);
B(4,:) = B_prime(2,:);

C = [0, 0, 1, 0];
D = [0];

%% Task 3.4.1


myss = ss(A,B,C,D);
[num,den] = ss2tf(A,B,C,D);
G = tf(myss)




%% Task 3.5.1
% Compute poles
P = pole(G);

% Display poles
disp('Poles of the system:');
disp(P);

% Plot root locus
%rlocus(G);
%title('Root Locus Plot');



% picked poles at -475, -45, -5
% equate coefficients of closed-loop char. equation and desired char. equation
% in order to find the controller gains. 

K_p = -267.1;
K_i = -1358.6;
K_d = -0.556;

pidC = pid(K_p, K_i, K_d);   % PID controller
%pidC = pid(-61, -341, -0.127);
H = feedback(pidC*G, 1);             % Closed-loop transfer function
%step(H);                          % Step response


%% Task 3.6.1

% we get dx = Ax + B*[v_m ; d], y = theta_b

beta_12 = l_w;
beta_22 = l_b;

beta = [beta_11, beta_12;
        beta_21, beta_22];

B_prime = gamma \ beta;
B = zeros(4,2);
B(2,:) = B_prime(1,:);
B(4,:) = B_prime(2,:);

%% Task 3.7.1

B_for_poking = B;
C_for_full_observability = eye(4);
D_for_full_observability_and_poking = zeros(4,2);

% the signals look good form wise but the "y" scale is incorrect/different

%% Task 3.8.1


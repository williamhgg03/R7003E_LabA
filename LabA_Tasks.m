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

 xacc_w = (m_b*l_b*l_w(angacc_b*cos(angdis_b) + angvel_b^2 * sin(angdis_b))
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

%% Task 3.2.1 

We pick the point: 
angdis_b = 0, 
angvel_b = 0, 
xvel_w = 0, 
T_m = 0

This corresponds to the segway standing upright and not moving, 
we will be able to stabilize the system around this point using control
design.

%}

syms x_w dx_w theta_b dtheta_b v_m

% -----------------------
% constants (evaluate at theta_b = 0)
% -----------------------
J_b    = I_b + m_b*l_b^2;
M      = I_w/l_w + l_w*m_b + l_w*m_w;

% motor / viscous combos
motor_drive = K_t / R_m;               % multiplies v_m
motor_back  = (K_e*K_t) / R_m;         % back-emf contribution
visc_total  = b_f + motor_back;        % total viscous coefficient

% effective denominators (evaluated at cos(theta_b)=1)
Den_theta = J_b - (m_b^2 * l_b^2 * l_w) / M;
Den_x     = M   - (m_b^2 * l_b^2 * l_w) / J_b;

% coefficient factors at linearization (cos=1)
G_theta = 1 + (m_b * l_b) / M;                 % from ddtheta_b equation
G_x     = 1 + (m_b * l_b * l_w) / J_b;         % from ddx_w equation

% gravity coupling constant used in ddx_w numerator
Cx_grav = (m_b^2 * l_b^2 * l_w * g) / J_b;    % multiplies theta_b (with negative sign)
% gravity coupling constant used in ddtheta_b numerator
Cth_grav = m_b * l_b * g;                      % multiplies theta_b

% -----------------------
% Linearized EOMs (first-order)
% -----------------------

% ddtheta_b linearized
% Expand ddtheta_b into separate linear contributions:
% ddtheta_b = a_th_th * theta_b + a_th_x * dx_w + a_th_dth * dtheta_b + a_th_vm * v_m
a_th_th  = Cth_grav / Den_theta;
a_th_x   = ( G_theta * visc_total / l_w ) / Den_theta;
a_th_dth = - ( G_theta * visc_total ) / Den_theta;
a_th_vm  = - ( G_theta * motor_drive ) / Den_theta;

% therefore
ddtheta_b = a_th_th*theta_b + a_th_x*dx_w + a_th_dth*dtheta_b + a_th_vm*v_m;

% ddx_w linearized:
% Expand ddx_w into separate linear contributions:
% ddx_w = a_x_th * theta_b + a_x_x * dx_w + a_x_dth * dtheta_b + a_x_vm * v_m
a_x_th  = - Cx_grav / Den_x;
a_x_x   = - ( G_x * visc_total / l_w ) / Den_x;
a_x_dth =   ( G_x * visc_total ) / Den_x;
a_x_vm  =   ( G_x * motor_drive ) / Den_x;

% therefore
ddx_w = a_x_th*theta_b + a_x_x*dx_w + a_x_dth*dtheta_b + a_x_vm*v_m;

%% Task 3.3.1


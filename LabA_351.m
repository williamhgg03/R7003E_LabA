g = 9.8;
b_f = 0;
m_b = 0.381;
l_b = 0.112;
I_b = 0.00616;
m_w = 0.036;
l_w = 0.021;
I_w = 0.00000746;
R_m = 4.4;
l_m = 0;
b_m = 0;
K_e = 0.444;
K_t = 0.470;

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
beta_1 = K_t/R_m;

% bottom
gamma_21 = m_b*l_b;
gamma_22 = (I_b + m_b*l_b^2);

alpha_21 = 0;
alpha_22 = (K_e*K_t) / (R_m*l_w);
alpha_23 = m_b*l_b*g;
alpha_24 = -(K_e*K_t) / (R_m);
beta_2 = -(K_t)/(R_m);

% matrices

gamma = [gamma_11, gamma_12;
        gamma_21, gamma_22];

alpha = [alpha_11, alpha_12, alpha_13, alpha_14;
        alpha_21, alpha_22, alpha_23, alpha_24];

beta = [beta_1; beta_2];

A_prime = gamma \ alpha;
A = zeros(4, 4);
A(2,:) = A_prime(1,:);
A(4,:) = A_prime(2,:);
A(1,2) = 1;
A(3,4) = 1;

B_prime = gamma \ beta
B = zeros(4,1);
B(2,:) = B_prime(1,:);
B(4,:) = B_prime(2,:);

C = [0, 0, 1, 0];
D = [0];
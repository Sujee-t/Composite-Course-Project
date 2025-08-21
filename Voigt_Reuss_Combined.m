clc;
clear;

%% Fibre properties



E1f = 74;        %GPa
E2f = 74;        %GPa
G12f = 30.8;     %GPa
NU12f = 0.2;
G23f = 30.8;     %GPa
G13f = G12f; % For transversly isotropic material 

%% Matrix properties



Em = 3.35;       %GPa
NUm = 0.35;

%% Fibre compliance matrix


NU23f = (E2f./(2.*G23f))-1;
%NU23f = NU12f;

Sf11 = 1./E1f; Sf12 = (-NU12f)./E2f; Sf13 = (-NU12f)./E2f;
Sf21 = Sf12; Sf22 = 1./E2f; Sf23 = (-NU23f)./E2f;
Sf31 = Sf13; Sf32 = Sf23; Sf33 = 1./E2f;
Sf44 = 1./G23f;
Sf55 = 1./G13f;
Sf66 = 1./G12f;

Sf = [ Sf11 Sf12 Sf13 0 0 0;
     Sf12 Sf22 Sf23 0 0 0;
     Sf13 Sf23 Sf33 0 0 0;
     0 0 0 Sf44 0 0;
     0 0 0 0 Sf55 0;
     0 0 0 0 0 Sf66;];

disp('Compliance matrix Sf (GPa):');
disp(Sf)

%% Matrix compliance matrix


Gm = Em./(2.*(1+NUm));

Sm11 = 1./Em; Sm12 = (-NUm)./Em; Sm13 = (-NUm)./Em;
Sm21 = Sm12; Sm22 = 1./Em; Sm23 = (-NUm)./Em;
Sm31 = Sm13; Sm32 = Sm23; Sm33 = 1./Em;
Sm44 = 1./Gm;
Sm55 = 1./Gm;
Sm66 = 1./Gm;

Sm = [ Sm11 Sm12 Sm13 0 0 0;
     Sm12 Sm22 Sm23 0 0 0;
     Sm13 Sm23 Sm33 0 0 0;
     0 0 0 Sm44 0 0;
     0 0 0 0 Sm55 0;
     0 0 0 0 0 Sm66;];

disp('Compliance matrix Sm (GPa):');
disp(Sm)

%% Convert to stiffness matrices


% Now the stiffness matrix of the fibre and matrix material is inverse of;
%  the compliance matrix of the fibre and matrix material;

Cf = inv(Sf);
Cm = inv(Sm);
disp('Stiffness matrix Cm(GPa):');
disp(Cm)
disp('Stiffness matrix Cf(GPa):');
disp(Cf)

%% From Voigt Approximation



% Initialize the effective stiffness matrix
Ceff = zeros(6, 6);
Seff = zeros(6, 6);
Vf = linspace(0, 1, 100); %  Vf is a vector of 100 equallyspaced
% values from 0 (pure matrix) to 1 (pure fibre).
n = length(Vf);

% --- Initialize arrays ---
E1_voigt = zeros(1, n);
E2_voigt = zeros(1, n);
E3_voigt = zeros(1, n);
G12_voigt = zeros(1, n);
G13_voigt = zeros(1, n);
NU12_voigt = zeros(1, n);


% Loop through the volume fractions
for i = 1:n
    Vm = 1 - Vf(i);
    % Calculate the effective stiffness matrix for each volume fraction
    Ceff = ( Vf(i) .* Cf + Vm .* Cm );
    Seff = inv(Ceff);
    E1_voigt(i) = 1 / Seff(1,1);
    E2_voigt(i) = 1 / Seff(2,2);
    E3_voigt(i) = 1 / Seff(3,3);
    G12_voigt(i) = 1 / Seff(6,6);
    G13_voigt(i) = 1 / Seff(5,5);
    NU12_voigt(i) = -Seff(2,1) / Seff(1,1);

end

% === Display Results ===
disp('Effective Stiffness Matrix Ceff (GPa):');
disp(Ceff);
disp('Effective Compliance Matrix Seff (GPa):');
disp(Seff);
fprintf('E1: %f\n', E1_voigt);
fprintf('E2: %f\n', E2_voigt);
fprintf('E3: %f\n', E3_voigt);
fprintf('G12: %f\n', G12_voigt);
fprintf('G13: %f\n', G13_voigt);
fprintf('NU12: %f\n', NU12_voigt);

%% From Reuss Approximation

% --- Initialize arrays ---
E1_reuss = zeros(1, n);
E2_reuss = zeros(1, n);
E3_reuss = zeros(1, n);
G12_reuss = zeros(1, n);
G13_reuss = zeros(1, n);
NU12_reuss = zeros(1, n);

for k = 1:n
    Vm = 1 - Vf(k);
    % Calculate the effective compliance matrix for each volume fraction
    Seff = ( Vf(k) .* Sf + Vm .* Sm );
    E1_reuss(k) = 1 / Seff(1,1);
    E2_reuss(k) = 1 / Seff(2,2);
    E3_reuss(k) = 1 / Seff(3,3);
    G12_reuss(k) = 1 / Seff(6,6);
    G13_reuss(k) = 1 / Seff(5,5);
    NU12_reuss(k) = -Seff(2,1) / Seff(1,1);

end
% === Display Results ===
disp('Effective Compliance Matrix Seff (GPa):');
disp(Seff);
fprintf('E1: %f\n', E1_reuss);
fprintf('E2: %f\n', E2_reuss);
fprintf('E3: %f\n', E3_reuss);
fprintf('G12: %f\n', G12_reuss);
fprintf('G13: %f\n', G13_reuss);
fprintf('NU12: %f\n', NU12_reuss);

%% Plots

figure;
plot(Vf,E1_voigt,'b-', Vf, E1_reuss, 'r--', 'linewidth',1);
xlabel('Fibre Volume Fraction Vf'); ylabel('E1 (GPa)');
title('E1: Voigt vs Reuss');
legend('Voigt', 'Reuss');
grid on;

figure;
plot(Vf,E2_voigt,'g-',Vf,E2_reuss,'r-','linewidth', 2);
xlabel('Fibre Volume Fraction Vf'); ylabel('E2 (GPa)');
title('E2: Voigt vs Reuss');
legend('Voigt', 'Reuss');
grid on;

figure;
plot(Vf,E3_voigt,'c-',Vf,E3_reuss,'k-','linewidth', 2);
xlabel('Fibre Volume Fraction Vf'); ylabel('E3 (GPa)');
title('E3: Voigt vs Reuss');
legend('Voigt', 'Reuss');
grid on;

figure;
plot(Vf,G12_voigt,'b-',Vf,G12_reuss,'r--','linewidth', 1);
xlabel('Fibre Volume Fraction Vf'); ylabel('G12 (GPa)');
title('G12: Voigt vs Reuss');
legend('Voigt', 'Reuss');
grid on;

figure;
plot(Vf,G13_voigt,'c-',Vf,E3_reuss,'r-','linewidth', 2);
xlabel('Fibre Volume Fraction Vf'); ylabel('G13 (GPa)');
title('G13: Voigt vs Reuss');
legend('Voigt', 'Reuss');
grid on;

figure;
plot(Vf,NU12_voigt,'b-',Vf,NU12_reuss,'r-','linewidth', 2);
xlabel('Fibre Volume Fraction Vf'); ylabel('NU12');
title('NU12: Voigt vs Reuss');
legend('Voigt', 'Reuss');
grid on;
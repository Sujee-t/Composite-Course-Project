clc;
clear;

%% Mori-Tanaka Method


% Fibre properties

E1f = 74;        %GPa
E2f = 74;        %GPa
G12f = 30.8;     %GPa
NU12f = 0.2;
G23f = 30.8;     %GPa
G13f = G12f; 

% Matrix properties

E = 3.35;       %GPa
NU = 0.35;
G = (E./(2.*(1+NU)));
Vf = 0:0.01:1;
Vm = 1 - Vf;


%%

%% Hill's moduli
% For fibre material

E1f = 74; % E1f = 74 GPa
E2f = 74; % E2f = 74 GPa
G12f = 30.8; % G12f = 30.8 GPa
G23f = 30.8; % G23f = 30.8 GPa
NU12f = 0.2; % NU12f = 0.2
%{
kf = ((1./G23f)-(4./E2f)+(4.*(NU12f.^2)./E1f));
lf = 2.*kf.*NU12f ;
nf = E1f+ 4.*kf.*NU12f.^2;
mf = G23f;
pf = G12f;
%}
kf = G12f./(1-2.*NU12f);
lf = kf-2.*(G12f./3);
nf = kf + 4.*(G12f./3);
mf = G12f;
pf = G12f;

fprintf('kf: %.4f', kf);
fprintf('lf: %.4f', lf);
fprintf('nf: %.4f', nf);
fprintf('mf: %.4f', mf);
fprintf('pf: %.4f', pf);

%%

% For matrix material
%{
km = G./(1-2.*NU);
lm = km -(2.*G./3);
nm = km + (4.*G./3);
pm = G ;
mm = G ;
mm = pm ;

% For matrix material (isotropic)
km = ((1./G)-(4./E)+(4.*(NU.^2)./E));   % Bulk modulus
lm =  2.*km.*NU ;       % Correct lm for isotropic material
nm =  E+ 4.*km.*NU.^2;    % Alternative formula for nm
mm = G;                     % Shear modulus
pm = G;                     % Same as mm for isotropic
%}
km = G./(1-2.*NU);
lm = km-2.*(G./3);
nm = km + 4.*(G./3);
mm = G;
pm = G;

fprintf('km: %.4f', km);
fprintf('lm: %.4f', lm);
fprintf('mm: %.4f', mm);
fprintf('nm: %.4f', nm);
fprintf('pm: %.4f', pm);
%%

k = (Vf.*kf.*(km+mm)+Vm.*km.*(kf+mm))./((Vf.*(km+mm))+(Vm.*(kf+km)));
l = (Vf.*lf.*(km+mm)+ Vm.*lm.*(kf+mm))./(Vf.*(km+mm)+Vm.*(kf+mm));
n = Vm.*nm+Vf.*nf+(1-Vf.*lf-Vm.*lm).*((lf-lm)./(kf-mm));
a = ((mf.*mm.*(km+2.*mm))+(km.*mm.*(Vf.*mf+Vm.*mm)));
b = (km.*mm + (km+2.*mm).*(Vf.*mm + Vm.*mf));
m = a./b;
p = (2.*Vf.*pm.*pf+Vm.*(pm.*pf+pm.^2))./(2.*Vf.*pm+Vm.*(pf+pm));
%{
disp('k ='); disp(k);
disp('l ='); disp(l);
disp('n ='); disp(n);
disp('m ='); disp(m);
disp('p ='); disp(p);

fprintf('Vf    k    l     m    n   p\n');
for i = 1:length(Vf) 
    fprintf('%.2f   %.2f        %.2f        %.3f        %.2f           %.2f\n', ...
            Vf(i), k(i), l(i), m(i),  n(i), p(i));
end
%}
fprintf('Vf       k        l        m        n        p\n');
for i = 1:length(Vf) 
    fprintf('%-8.4f %-8.4f %-8.4f %-8.4f %-8.4f %-8.4f\n', ...
            Vf(i), k(i), l(i), m(i), n(i), p(i));
end
%%

%% Effective properties

G12Star = p;
G23Star = m;
NU12Star = l./(2.*k);
E1Star = n - 4.*k.*(NU12Star.^2);
c = ((1./G23Star)-(1./k)+(4.*(NU12Star.^2)./E1Star));
E2Star = 4./c;

fprintf('E1Star(GPa): %f\n ', E1Star);
fprintf('E2Star(GPa): %f\n ', E2Star);
fprintf('NU12Star : %f\n ', NU12Star);
fprintf('G12Star(GPa): %f\n ', G12Star);
fprintf('G23Star(GPa): %f\n ', G23Star);



fprintf('Vf    E1*(GPa)  E2*(GPa)  NU12*   G12*(GPa) G23*(GPa)\n');
for i = 1:length(Vf)
    fprintf('%.4f   %.4f     %.2f     %.3f    %.4f      %.4f\n', ...
            Vf(i), E1Star(i), E2Star(i), NU12Star(i), G12Star(i), G23Star(i));
end
%%

% E1* vs Vf
figure;
plot(Vf, E1Star, 'r', 'Linewidth' , 2);
xlabel('Fibre Volume Fraction Vf');
ylabel('E_{1}^* (GPa)');
title('E_{1}^* (GPa) vs Vf');
grid on;
%%
% E2* vs Vf
figure;
plot(Vf, E2Star, 'g', 'Linewidth' , 2);
xlabel('Fibre Volume Fraction Vf');
ylabel('E_{2}^* (GPa)');
title('E_{2}^* (GPa) vs Vf');
grid on;
%%
% G12* vs Vf
figure;
plot(Vf, G12Star, 'b', 'Linewidth' , 2);
xlabel('Fibre Volume Fraction Vf');
ylabel('G_{12}^* (GPa)');
title('G_{12}^* (GPa) vs Vf');
grid on;
%%
% G23* vs Vf
figure;
plot(Vf, G23Star, 'm', 'Linewidth' , 2);
xlabel('Fibre Volume Fraction Vf');
ylabel('G_{23}^* (GPa)');
title('G_{23}^* (GPa) vs Vf');
grid on;
%%
% NU12* vs Vf
figure;
plot(Vf, NU12Star, 'k', 'Linewidth' , 2);
xlabel('Fibre Volume Fraction Vf');
ylabel('NU_{12}^* (GPa)');
title('NU_{12}^* (GPa) vs Vf');
grid on;
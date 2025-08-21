clc;
clear;

% Fibre properties (isotropic)
E1f = 74; % GPa
E2f = 74; % GPa
G12f = 30.8; % GPa
nu12f = 0.2;
G23f = 30.8; % GPa

% Matrix properties (isotropic)
Em = 3.35; % GPa
num = 0.35;
Gm = Em / (2 * (1 + num));

% Phase moduli
kf = E1f / (3 * (1 - 2 * nu12f));
lf = kf - 2 * (G12f / 3);
mf = G12f;
nf = kf + 4 * (G12f / 3);
pf = G12f;

km = Em / (3 * (1 - 2 * num));
lm = km - 2 * (Gm / 3);
mm = Gm;
nm = km + 4 * (Gm / 3);
pm = Gm;

% Range of volume fractions
Vf_array = 0:0.01:1;
num_points = length(Vf_array);

% Initialize arrays to store results
kstar = zeros(num_points, 1);
lstar = zeros(num_points, 1);
mstar = zeros(num_points, 1);
nstar = zeros(num_points, 1);
pstar = zeros(num_points, 1);

% Function handle for finding valid solutions
get_valid_solution = @(sols, lower_bound, upper_bound) select_valid_solution(sols, lower_bound, upper_bound);

% Solve for each volume fraction
for i = 1:num_points
    Vf = Vf_array(i);
    Vm = 1 - Vf;
    
    fprintf('Vf = %.2f\n', Vf);
    
    % Solve for mstar using the first equation
    syms m_star real
    eqn1 = (Vf*kf)/(kf+m_star) + (Vm*km)/(km+m_star) == 2*((Vf*mm)/(mm-m_star) + (Vm*mf)/(mf-m_star));
    m_solutions = solve(eqn1, m_star);
    mstar(i) = get_valid_solution(m_solutions, min(mf, mm), max(mf, mm));
    
    % Solve for pstar using the second equation
    syms p_star real
    eqn2 = 1/(2*p_star) == Vf/(p_star-pf) + Vm/(p_star-pm);
    p_solutions = solve(eqn2, p_star);
    pstar(i) = get_valid_solution(p_solutions, min(pf, pm), max(pf, pm));
    
    % Solve for kstar using the third equation
    syms k_star real
    eqn3 = 1/(k_star+mstar(i)) == Vf/(kf+mstar(i)) + Vm/(km+mstar(i));
    k_solutions = solve(eqn3, k_star);
    kstar(i) = get_valid_solution(k_solutions, min(kf, km), max(kf, km));
    
    % Now solve for lstar and nstar using the equation from the image
    syms l_star n_star real
    
    % First part of the equation: (k* - kf)/(l* - lf) = (k* - km)/(l* - lm)
    eqn4 = (kstar(i) - kf)/(l_star - lf) == (kstar(i) - km)/(l_star - lm);
    
    % Second part of the equation: (k* - kf)/(l* - lf) = (kf - km)/(lf - lm)
    eqn5 = (kstar(i) - kf)/(l_star - lf) == (kf - km)/(lf - lm);
    
    % Solve for l_star using eqn5
    l_solutions = solve(eqn5, l_star);
    lstar(i) = get_valid_solution(l_solutions, min(lf, lm), max(lf, lm));
    
    % Now solve for n_star using the third part of the equation:
    % (k* - kf)/(l* - lf) = (l* - Vf*lf - Vm*lm)/(n* - Vf*nf - Vm*nm)
    eqn6 = (kstar(i) - kf)/(lstar(i) - lf) == (lstar(i) - Vf*lf - Vm*lm)/(n_star - Vf*nf - Vm*nm);
    n_solutions = solve(eqn6, n_star);
    nstar(i) = get_valid_solution(n_solutions, min(nf, nm), max(nf, nm));
    
    % Display results for this volume fraction
    fprintf('  mstar = %.4f GPa\n', mstar(i));
    fprintf('  pstar = %.4f GPa\n', pstar(i));
    fprintf('  kstar = %.4f GPa\n', kstar(i));
    fprintf('  lstar = %.4f GPa\n', lstar(i));
    fprintf('  nstar = %.4f GPa\n\n', nstar(i));
end

%% Effective properties

G12Star = pstar;
G23Star = mstar;
NU12Star = lstar./(2.*kstar);
E1Star = nstar - 4.*kstar.*(NU12Star.^2);
c = ((1./G23Star)-(1./kstar)+(4.*(NU12Star.^2)./E1Star));
E2Star = 4./c;

fprintf('E1Star(GPa): %f\n ', E1Star);
fprintf('E2Star(GPa): %f\n ', E2Star);
fprintf('NU12Star : %f\n ', NU12Star);
fprintf('G12Star(GPa): %f\n ', G12Star);
fprintf('G23Star(GPa): %f\n ', G23Star);

% % Create a figure for plotting the effective properties

figure('Position', [100, 100, 800, 600]);

% 1. Plot for E1*
subplot(3,3,1);
plot(Vf_array, E1Star, 'b-', 'LineWidth', 2); 
xlabel('Fiber Volume Fraction (Vf)');
ylabel('Modulus (GPa)');
title('Young''s Moduli');
legend('E1*', 'Location', 'northwest');
grid on;
xlim([0 1]);

% 1. Plot for E2*
subplot(3,3,2);
plot(Vf_array, E2Star, 'r-', 'LineWidth', 2);
xlabel('Fiber Volume Fraction (Vf)');
ylabel('Modulus (GPa)');
title('Young''s Moduli');
legend('E2*', 'Location', 'northwest');
grid on;
xlim([0 1]);

% 2. Plot for NU12*
subplot(3,3,3);
plot(Vf_array, NU12Star, 'k-', 'LineWidth', 2);
xlabel('Fiber Volume Fraction (Vf)');
ylabel('Poisson''s Ratio');
title('NU12*');
grid on;
xlim([0 1]);

% 3. Plot for G12*
subplot(3,3,4);
plot(Vf_array, G12Star, 'm-', 'LineWidth', 2);
xlabel('Fiber Volume Fraction (Vf)');
ylabel('Shear Modulus (GPa)');
title('G12*');
grid on;
xlim([0 1]);

% 4. Plot for G23*
subplot(3,3,5);
plot(Vf_array, G23Star, 'g-', 'LineWidth', 2);
xlabel('Fiber Volume Fraction (Vf)');
ylabel('Shear Modulus (GPa)');
title('G23*');
grid on;
xlim([0 1]);

sgtitle('Effective Composite Properties');


% Function to select valid solution
function selected = select_valid_solution(solutions, lower_bound, upper_bound)
    % Convert to double for numerical operations
    sols_numeric = double(solutions);
    
    % Filter out invalid solutions (complex or negative)
    valid_sols = sols_numeric(imag(sols_numeric) == 0 & real(sols_numeric) > 0);
    
    if isempty(valid_sols)
        selected = NaN;
        warning('No valid solutions found');
        return;
    end
    
    % Prefer solutions within the bounds of constituent properties
    bounded_sols = valid_sols(valid_sols >= lower_bound & valid_sols <= upper_bound);
    
    if ~isempty(bounded_sols)
        % If multiple solutions in range, choosing middle one
        selected = median(bounded_sols);
    else
        % If no solutions in range, choosing closest to range
        [~, idx] = min(min(abs(valid_sols - lower_bound), abs(valid_sols - upper_bound)));
        selected = valid_sols(idx);
    end
end
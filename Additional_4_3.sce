
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
function y = sinc_normalized(v)
    y = ones(1, length(v));
    ind = find(abs(v) > 1d-12);
    y(ind) = sin(%pi*v(ind)) ./ (%pi*v(ind));
endfunction

tau = 1; Tp = 3; // illustrative values in seconds; Tp >= 2*tau
F = linspace(-4/tau, 4/tau, 4001);
Xa = tau * sinc_normalized(F*tau).^2;
tol = 1d-10 * tau;
valid = find(Xa > tol);
nulls = find(Xa <= tol);
phase = %nan * ones(1, length(F));
phase(valid) = 0;

scf(0); clf();
subplot(2,1,1);
plot(F, Xa, "b-");
xlabel("F (Hz)"); ylabel("|Xa(F)|");
title("Triangular pulse: magnitude, tau = 1 s"); xgrid();
subplot(2,1,2);
plot(F, phase, "r-");
plot(F(nulls), zeros(1, length(nulls)), "ro");
ax = gca(); ax.data_bounds = [-4/tau, -0.5; 4/tau, 0.5];
xlabel("F (Hz)"); ylabel("Phase (rad)");
title("Phase zero except at excluded spectral nulls"); xgrid();
xs2png(0, "graphics/extra4-3a_scilab.png");

t = linspace(-1.5*Tp, 1.5*Tp, 6001);
local_t = t - Tp*floor(t/Tp + 0.5);
xp = 1 - abs(local_t)/tau;
xp(find(xp < 0)) = 0;
k = -12:12;
Fk = k/Tp;
ck = (tau/Tp) * sinc_normalized(k*tau/Tp).^2;
ck(find(ck <= 1d-12)) = 0;

scf(1); clf();
subplot(3,1,1);
plot(t, xp, "b-");
xlabel("t (s)"); ylabel("xp(t)");
title("Periodic extension: tau = 1 s, Tp = 3 s"); xgrid();
subplot(3,1,2);
plot2d3(k, ck, 2); plot(k, ck, "bo");
xlabel("Harmonic index k"); ylabel("c_k");
title("Continuous-time Fourier-series coefficients"); xgrid();
subplot(3,1,3);
plot(F, Xa, "b-"); plot(Fk, Tp*ck, "ro");
xlabel("F (Hz)"); ylabel("Xa(F) and Tp*c_k");
title("Scaled coefficients sample the CTFT envelope"); xgrid();
xs2png(1, "graphics/extra4-3bc_scilab.png");

// Independent coefficient integration, using even symmetry.
q = linspace(0, tau, 8001);
ck_num = zeros(1, length(k));
for p = 1:length(k)
    integrand = (1-q/tau) .* cos(2*%pi*k(p)*q/Tp);
    ck_num(p) = (2/Tp) * inttrap(q, integrand);
end
mprintf("c_0 = %.10f\n", tau/Tp);
mprintf("Max coefficient error = %.3e\n", max(abs(ck_num-ck)));

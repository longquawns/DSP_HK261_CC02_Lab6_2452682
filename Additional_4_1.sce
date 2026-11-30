// Problem 4.1: xa(t) = A*abs(sin(pi*t/tau)), period tau.
// The stems show impulse AREAS |c_k|^2, not finite PSD heights.
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
A = 1; tau = 1; // Illustrative values only; A>0, tau>0.
t = linspace(-tau, 2*tau, 2401);
xa = A*abs(sin(%pi*t/tau));
k = -6:6;
ck = 2*A ./ (%pi*(1-4*k.^2));
qk = abs(ck).^2;

scf(0); clf();
f = gcf(); f.figure_size = [1100, 800];
subplot(2,1,1);
plot(t/tau, xa/A, "b-");
xlabel("t / tau"); ylabel("xa(t) / A");
title("Full-wave rectified sinusoid: period tau"); xgrid();
subplot(2,1,2);
plot2d3(k, qk/A^2, 2); plot(k, qk/A^2, "bo");
xlabel("F*tau = k"); ylabel("|c_k|^2 / A^2");
title("PSD line areas; infinitely many harmonics, |k|<=6 shown");
xgrid();
xs2png(0, "graphics/extra4-1_power.png");

// Independent integration of one rectified period.
t1 = linspace(0, tau, 16001);
x1 = A*sin(%pi*t1/tau);
Ptime = inttrap(t1, x1.^2)/tau;
cn = zeros(1, length(k));
for p = 1:length(k)
    cn(p) = inttrap(t1, x1.*exp(-%i*2*%pi*k(p)*t1/tau))/tau;
end
kc = -1000:1000;
cc = 2*A ./ (%pi*(1-4*kc.^2));
Pfreq = sum(abs(cc).^2);
if abs(Ptime-A^2/2) > 1d-8*A^2 then
    error("Time-domain power check failed.");
end
if abs(Pfreq-A^2/2) > 1d-8*A^2 then
    error("Parseval check failed.");
end
if max(abs(cn-ck)) > 1d-6*A then
    error("Fourier-series coefficient check failed.");
end
mprintf("Time-domain power: %.12f\n", Ptime);
mprintf("Truncated frequency-domain power: %.12f\n", Pfreq);
mprintf("Exact power A^2/2: %.12f\n", A^2/2);
mprintf("Coefficient integration error: %.3e\n", max(abs(cn-ck)));

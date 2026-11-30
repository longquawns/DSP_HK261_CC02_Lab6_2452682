// Problem 4.5. DTFS convention: analysis includes 1/N.
// In angular frequency, PSD impulse areas are 2*pi*|c_k|^2.
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
N = 8; n = 0:N-1;
x = 2 + 2*cos(%pi*n/4) + cos(%pi*n/2);
x = x + 0.5*cos(3*%pi*n/4);
ck = zeros(1, N);
for k = 0:N-1
    ck(k+1) = sum(x.*exp(-%i*2*%pi*k*n/N))/N;
end
expected = [2, 1, 0.5, 0.25, 0, 0.25, 0.5, 1];
err = max(abs(ck-expected));
Ptime = sum(abs(x).^2)/N;
Pfreq = sum(abs(ck).^2);
if err > 1d-12 | abs(Ptime-53/8) > 1d-12 then
    error("DTFS or time-domain power check failed.");
end
if abs(Pfreq-Ptime) > 1d-12 then
    error("Parseval check failed.");
end
ck(find(abs(ck)<1d-12)) = 0;
// A signed-frequency representation of the SAME eight harmonics.
ks = -4:3;
q = abs(ck(pmodulo(ks,N)+1)).^2;

scf(0); clf();
f = gcf(); f.figure_size = [1100, 800];
subplot(2,1,1);
plot2d3(n, x, 2); plot(n, x, "bo");
xlabel("n"); ylabel("x(n)");
title("One fundamental period, N=8"); xgrid();
subplot(2,1,2);
plot2d3(ks/4, q, 2); plot(ks/4, q, "bo");
xlabel("omega / pi"); ylabel("Power per harmonic |c_k|^2");
title("PSD impulses have areas 2*pi times these weights");
xgrid();
xs2png(0, "graphics/extra4-5_power.png");
mprintf("Max DTFS coefficient error: %.3e\n", err);
mprintf("Time-domain power: %.12f\n", Ptime);
mprintf("Frequency-domain power: %.12f\n", Pfreq);
mprintf("Exact power: 53/8 = %.12f\n", 53/8);

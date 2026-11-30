// Run from the project root.
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
w = linspace(-%pi, %pi, 2001);
H = 1 ./ (1 + 0.1*exp(-%i*w) + 0.2*exp(-2*%i*w));
mag = abs(H);
ph = atan(imag(H), real(H));

scf(0); clf();
subplot(2,1,1);
plot(w, mag, "b-");
xlabel("w (rad/sample)"); ylabel("Magnitude |H|");
title("Magnitude of the frequency response"); xgrid();
subplot(2,1,2);
plot(w, ph, "r-");
xlabel("w (rad/sample)"); ylabel("Phase (rad)");
title("Phase of the frequency response"); xgrid();
xs2png(0, "graphics/ex4.png");
mprintf("|H(0)| = %.8f\n", 1/1.3);
mprintf("|H(pi)| = %.8f\n", 1/1.1);

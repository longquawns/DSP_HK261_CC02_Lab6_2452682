// Run from the project root. Exported figures use existing report paths.
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
w = linspace(-%pi, %pi, 2001); // includes 0 and +/-pi/2
X1 = 1 ./ (1 - 0.1*exp(-%i*w));
X2 = 1 + exp(-%i*w) + exp(-2*%i*w) + exp(-3*%i*w);

mag1 = abs(X1);
ph1 = atan(imag(X1), real(X1));
mag2 = abs(X2);
tol = 1d-10 * max(mag2);
valid = find(mag2 > tol);
ph2 = %nan * ones(1, length(w));
ph2(valid) = atan(imag(X2(valid)), real(X2(valid)));
mag2(find(mag2 <= tol)) = 0;

scf(0); clf();
subplot(2,1,1);
plot(w, mag1, "b-");
xlabel("w (rad/sample)"); ylabel("Magnitude |X1|");
title("Magnitude spectrum of 0.1^n u(n)"); xgrid();
subplot(2,1,2);
plot(w, ph1, "r-");
xlabel("w (rad/sample)"); ylabel("Phase (rad)");
title("Phase spectrum of 0.1^n u(n)"); xgrid();
xs2png(0, "graphics/ex3-1.png");

scf(1); clf();
subplot(2,1,1);
plot(w, mag2, "b-");
xlabel("w (rad/sample)"); ylabel("Magnitude |X2|");
title("Magnitude spectrum of the four-sample pulse"); xgrid();
subplot(2,1,2);
plot(w, ph2, "r-");
xlabel("w (rad/sample)"); ylabel("Phase (rad)");
title("Phase omitted at spectral zeros"); xgrid();
xs2png(1, "graphics/ex3-2.png");

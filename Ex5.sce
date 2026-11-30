// DSP Lab 6, Exercise 5. Frequencies are in rad/sample.
// Run from the LaTeX project root. PNG exports are optional.
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
w = linspace(-%pi, %pi, 2401);
X = 1 ./ (1 - 0.5*exp(-%i*w));
H = 1 + exp(-%i*w);
Y = H .* X;

function p = phase_masked(Z)
    p = atan(imag(Z), real(Z));
    z = find(abs(Z) < 1d-10);
    p(z) = %nan;
endfunction

scf(0); clf();
f = gcf(); f.figure_size = [1200, 900];
Z = list(X, H, Y);
names = ["Input X"; "System H"; "Output Y"];
for r = 1:3
    subplot(3,2,2*r-1);
    plot(w/%pi, abs(Z(r)), "b-");
    xlabel("omega / pi"); ylabel("Magnitude");
    title(names(r) + ": magnitude"); xgrid();
    subplot(3,2,2*r);
    plot(w/%pi, phase_masked(Z(r))/%pi, "r-");
    xlabel("omega / pi"); ylabel("Phase / pi");
    title(names(r) + ": phase (zeros excluded)"); xgrid();
end
xs2png(0, "graphics/Ex5_spectra.png");

// Independent time-domain check, keeping the full convolution tail.
n = 0:80;
x = 0.5.^n;
yc = conv(x, [1, 1]);
y = 3*0.5.^n;
y(1) = 1; // n = 0 must be handled separately.
err_time = max(abs(yc(1:length(n))-y));
// Direct DTFT of the derived output; the omitted tail is negligible.
Ysum = y * exp(-%i*n'*w);
err_freq = max(abs(Ysum-Y));
if err_time > 1d-12 | err_freq > 1d-10 then
    error("Exercise 5 verification failed.");
end
mprintf("Convolution check: %.3e\n", err_time);
mprintf("DTFT check: %.3e\n", err_freq);
mprintf("y(0) = %.1f; Y(0) = %.1f\n", y(1), sum(y));

scf(1); clf();
plot2d3(0:20, y(1:21), 2);
plot(0:20, y(1:21), "bo");
xlabel("n"); ylabel("y(n)");
title("Output: y(0)=1; y(n)=3*(0.5)^n for n>=1"); xgrid();
xs2png(1, "graphics/Ex5_output.png");

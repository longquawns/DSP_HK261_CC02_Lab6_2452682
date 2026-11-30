// Exercise 4.2: magnitude and phase spectra (a > 0, A > 0)
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
a = 1;                              // decay constant
A = 1;                              // amplitude
Om = linspace(-10*a, 10*a, 2001);       // analogue frequency grid (rad/s)

// (a) one-sided: X_a(jW) = A/(a + jW)
Xa    = A ./ (a + %i*Om);
mag_a = abs(Xa);
ph_a  = atan(imag(Xa), real(Xa));

// (b) two-sided: X_b(jW) = 2aA/(a^2 + W^2)
Xb    = 2*a*A ./ (a^2 + Om.^2);
mag_b = abs(Xb);
ph_b  = atan(imag(Xb), real(Xb));

// Figure 0: part (a)
scf(0); clf();
subplot(2,1,1);
plot(Om, mag_a, 'b-');
xlabel('ω (rad/s)');
ylabel('|X_a(jω)|');
title('Magnitude spectrum of A e^{-at} u(t)');
xgrid();

subplot(2,1,2);
plot(Om, ph_a, 'r-');
xlabel('ω (rad/s)');
ylabel('∠X_a(jω) (rad)');
title('Phase spectrum of A e^{-at} u(t)');
xgrid();

xs2png(0, "graphics/extra4-2a.png");

// Figure 1: part (b)
scf(1); clf();
subplot(2,1,1);
plot(Om, mag_b, 'b-');
xlabel('ω (rad/s)');
ylabel('|X_b(jω)|');
title('Magnitude spectrum of A e^{-a|t|}');
xgrid();

subplot(2,1,2);
plot(Om, ph_b, 'r-');
xlabel('ω (rad/s)');
ylabel('∠X_b(jω) (rad)');
title('Phase spectrum of A e^{-a|t|}');
xgrid();

xs2png(1, "graphics/extra4-2b.png");

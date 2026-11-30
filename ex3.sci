// Magnitude and phase spectra of two signals:
//   x1(n) = 0.1^n u(n)
//   x2(n) = delta(n) + delta(n-1) + delta(n-2) + delta(n-3)

w = linspace(-%pi, %pi, 1000);       // one period of the DTFT

// DTFT of x1(n) = 0.1^n u(n): X1 = 1 / (1 - 0.1 e^{-jw})
a  = 0.1;
X1 = 1 ./ (1 - a * exp(-%i * w));

// DTFT of x2(n): X2 = 1 + e^{-jw} + e^{-j2w} + e^{-j3w}
X2 = exp(-%i*0*w) + exp(-%i*1*w) + exp(-%i*2*w) + exp(-%i*3*w);

// Magnitude and phase (radians, four-quadrant)
mag1 = abs(X1);
ph1  = atan(imag(X1), real(X1));

mag2 = abs(X2);
ph2  = atan(imag(X2), real(X2));

// Figure 0: x1(n) = 0.1^n u(n)
scf(0); clf();

subplot(2,1,1);
plot(w, mag1, 'b-');
xlabel('ω (rad/sample)');
ylabel('|X₁(e^{jω})|');
title('Magnitude spectrum of 0.1^n u(n)');
xgrid();

subplot(2,1,2);
plot(w, ph1, 'r-');
xlabel('ω (rad/sample)');
ylabel('∠X₁(e^{jω}) (rad)');
title('Phase spectrum of 0.1^n u(n)');
xgrid();

// Figure 1: x2(n) = delta(n) + delta(n-1) + delta(n-2) + delta(n-3)
scf(1); clf();

subplot(2,1,1);
plot(w, mag2, 'b-');
xlabel('ω (rad/sample)');
ylabel('|X₂(e^{jω})|');
title('Magnitude spectrum of four-sample pulse');
xgrid();

subplot(2,1,2);
plot(w, ph2, 'r-');
xlabel('ω (rad/sample)');
ylabel('∠X₂(e^{jω}) (rad)');
title('Phase spectrum of four-sample pulse');
xgrid();

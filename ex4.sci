// Magnitude and phase spectra of H(e^{jw}) = 1/(1 + 0.1e^{-jw} + 0.2e^{-j2w})

w = linspace(-%pi, %pi, 1000);       // one period of the DTFT

H = 1 ./ (1 + 0.1*exp(-%i*w) + 0.2*exp(-%i*2*w));

mag = abs(H);                        // magnitude spectrum
ph  = atan(imag(H), real(H));        // phase spectrum (radians, principal value)

scf(0); clf();

subplot(2,1,1);
plot(w, mag, 'b-');
xlabel('ω (rad/sample)');
ylabel('|H(e^{jω})|');
title('Magnitude spectrum of H(e^{jω})');
xgrid();

subplot(2,1,2);
plot(w, ph, 'r-');
xlabel('ω (rad/sample)');
ylabel('∠H(e^{jω}) (rad)');
title('Phase spectrum of H(e^{jω})');
xgrid();

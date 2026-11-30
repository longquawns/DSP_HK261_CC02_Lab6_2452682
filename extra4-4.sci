// Exercise 4.4: periodic signal, DTFS spectra and Parseval check
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end
N  = 6;
xp = [3 2 1 0 1 2];                    // one period, n = 0..5 (arrow at n = 0)

// Periodic extension for plotting (index always in 1..N)
n  = -8:11;
xn = xp(n - N*floor(n/N) + 1);

// DTFS coefficients: c_k = (1/N) sum x(n) exp(-j 2 pi k n / N)
// Scilab's fft uses the same sign convention.
c = fft(xp, -1) / N;
tol = 1d-10 * max(abs(c));
c(abs(c) <= tol) = 0;                  // set round-off values (~1e-16) to exact zero

// Line spectrum over k = -2..3
kk  = -2:3;
ck  = c(kk - N*floor(kk/N) + 1);
wk  = 2*%pi*kk/N;                      // line frequencies (rad/sample)
mag = abs(ck);

// Phase is defined only at lines where |c_k| > 0
valid = find(mag > tol);
wk_ph = wk(valid);
ph    = atan(imag(ck(valid)), real(ck(valid)));
ph(abs(ph) <= tol) = 0;

// Helper: draw a stem plot with a white-filled circle marker on top
function draw_stem(x, y)
    m  = length(x);
    xs = matrix([x(:)'; x(:)'; %nan*ones(1, m)], 1, -1);
    ys = matrix([zeros(1, m); y(:)'; %nan*ones(1, m)], 1, -1);

    // 1. Stem lines in black (use style=2 for blue stems)
    plot2d(xs, ys, style=1);
    e_stem = gce();
    e_stem.children.thickness = 1.5;

    // 2. Red circle markers with a white background so they sit on top of the stems
    plot(x, y, 'ro');
    e_mark = gce();
    e_mark.children.mark_background = color("white");
    e_mark.children.mark_size_unit = "point";
    e_mark.children.mark_size = 6;
    e_mark.children.thickness = 1.5;
endfunction

f = scf(0); clf();
f.background = color("white");

// (1) Signal x(n)
subplot(3,1,1);
draw_stem(n, xn);
ax = gca();
ax.data_bounds = [min(n)-0.5, -0.4; max(n)+0.5, max(xn)+0.5];
xlabel('n');
ylabel('x(n)');
title('Periodic signal x(n)');
xgrid();

// (2) Magnitude line spectrum
subplot(3,1,2);
draw_stem(wk, mag);
ax = gca();
ax.data_bounds = [-%pi-0.2, -0.2; %pi+0.2, max(mag)+0.3];
xlabel('ω (rad/sample)');
ylabel('|c_k|');
title('Magnitude spectrum (DTFS)');
xgrid();

// (3) Phase line spectrum
subplot(3,1,3);
draw_stem(wk_ph, ph);
ax = gca();
ax.data_bounds = [-%pi-0.2, -0.5; %pi+0.2, 0.5];
xlabel('ω (rad/sample)');
ylabel('∠c_k (rad)');
title('Phase spectrum (DTFS)');
xgrid();

// Parseval check
Pt = sum(abs(xp).^2) / N;              // time-domain power
Pf = sum(abs(c).^2);                   // frequency-domain power
mprintf("Time-domain power      = %.6f\n", Pt);
mprintf("Frequency-domain power = %.6f\n", Pf);

xs2png(0, "graphics/extra4-4.png");

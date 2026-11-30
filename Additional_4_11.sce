// Problem 4.11. All calculation and graphics use Scilab.
// Run from the report project root; the script creates graphics/.
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end

function v = x_given(n)
    v = zeros(1,length(n));
    v(find(n == -3)) = 1;
    v(find(n == -1)) = -1;
    v(find(n == 0)) = 2;
    v(find(n == 1)) = 3;
endfunction

n = -6:4;
x = x_given(n);
xe = (x + x_given(-n))/2;
xo = (x - x_given(-n))/2;
xe_advanced = (x_given(n+2) + x_given(-n-2))/2;
y = xe_advanced - %i*xo;
expected = zeros(1,length(n));
expected(find(n == -5)) = 0.5;
expected(find(n == -3)) = 1-0.5*%i;
expected(find(n == -2)) = 2;
expected(find(n == -1)) = 1+2*%i;
expected(find(n == 1)) = 0.5-2*%i;
expected(find(n == 3)) = 0.5*%i;
err_samples = max(abs(y-expected));

// Direct finite DTFT sums, independent of the even/odd calculation.
w = linspace(-%pi,%pi,2401);
E = exp(-%i*n'*w);
X = x*E;
Y_direct = y*E;
Y_target = imag(X) + real(X).*exp(2*%i*w);
err_spectrum = max(abs(Y_direct-Y_target));
if err_samples > 1d-12 | err_spectrum > 1d-10 then
    error("Problem 4.11 verification failed.");
end
mprintf("Sample check: %.3e\n",err_samples);
mprintf("Spectrum check: %.3e\n",err_spectrum);
mprintf("Real and imaginary parts of y(n), with indices:\n");
disp([n',real(y)',imag(y)']);

scf(0); clf();
f = gcf(); f.figure_size = [1100,1000];
subplot(3,1,1);
plot2d3(n,x,2); plot(n,x,"bo");
xlabel("n"); ylabel("x(n)");
title("Input: x(0)=2, finite support -3<=n<=1"); xgrid();
subplot(3,1,2);
plot2d3(n,real(y),2); plot(n,real(y),"bo");
xlabel("n"); ylabel("Real part of y(n)");
title("Re y(n) = xe(n+2): advance by two samples"); xgrid();
subplot(3,1,3);
plot2d3(n,imag(y),5); plot(n,imag(y),"ro");
xlabel("n"); ylabel("Imaginary part of y(n)");
title("Im y(n) = -xo(n): no time shift"); xgrid();
xs2png(0,"graphics/extra4-11_scilab.png");

// Problem 4.9: only (a), (f), and (g) require spectrum plots.
// The exact printed (e) generally has no ordinary DTFT.
clear; clc;
if ~isdir("graphics") then mkdir("graphics"); end

function Z = finite_dtft(n, x, w)
    Z = x * exp(-%i*n'*w);
endfunction

function p = phase_segments(Z)
    p = atan(imag(Z), real(Z));
    p(find(abs(Z)<1d-9)) = %nan;
    jumps = find(abs(diff(p)) > %pi);
    p(jumps+1) = %nan; // Do not join across principal-phase wraps.
endfunction

function make_plot(w, Z, nulls, name, id, filename)
    scf(id); clf();
    f = gcf(); f.figure_size = [1000, 750];
    subplot(2,1,1);
    plot(w/%pi, abs(Z), "b-");
    xlabel("omega / pi"); ylabel("Magnitude");
    title(name + ": magnitude"); xgrid();
    subplot(2,1,2);
    plot(w/%pi, phase_segments(Z)/%pi, "r-");
    plot(nulls/%pi, zeros(1,length(nulls)), "ro");
    ax = gca(); ax.data_bounds = [-1, -1.1; 1, 1.1];
    xlabel("omega / pi"); ylabel("Principal phase / pi");
    title("Open circles mark excluded spectral nulls"); xgrid();
    xs2png(id, filename);
endfunction

// Include all exact nulls in the plotting grid.
theta = acos(-1/4);
null_a = [-%pi,-2*%pi/3,-%pi/3,%pi/3,2*%pi/3,%pi];
null_g = [-%pi,-theta,0,theta,%pi];
w = gsort(unique([linspace(-%pi,%pi,2401),null_a,null_g]),"g","i");
Xa = finite_dtft(0:5, ones(1,6), w);
nf = -4:4;
Xf = finite_dtft(nf, 2-0.5*nf, w);
ng = -2:2;
Xg = finite_dtft(ng, ng, w);
make_plot(w,Xa,null_a,"4.9(a)",0,"graphics/extra4-9a.png");
// Part (f) has no zeros; no null markers are added.
scf(1); clf();
f = gcf(); f.figure_size = [1000, 750];
subplot(2,1,1); plot(w/%pi,abs(Xf),"b-");
xlabel("omega / pi"); ylabel("Magnitude");
title("4.9(f): magnitude, x(n)=2-n/2 on -4<=n<=4"); xgrid();
subplot(2,1,2); plot(w/%pi,phase_segments(Xf)/%pi,"r-");
xlabel("omega / pi"); ylabel("Principal phase / pi");
title("4.9(f): phase"); xgrid();
xs2png(1,"graphics/extra4-9f.png");
make_plot(w,Xg,null_g,"4.9(g)",2,"graphics/extra4-9g.png");

// Independent checks on a frequency grid away from 2*pi multiples.
wc = linspace(-3.1,3.1,602);
Za = exp(-%i*5*wc/2).*sin(3*wc)./sin(wc/2);
err_a = max(abs(Za-finite_dtft(0:5,ones(1,6),wc)));
nb = -80:0;
Zb = 1 ./ (1-0.5*exp(%i*wc));
err_b = max(abs(Zb-finite_dtft(nb,2.^nb,wc)));
nc = -4:80;
Zc = 256*exp(%i*4*wc)./(1-0.25*exp(-%i*wc));
err_c = max(abs(Zc-finite_dtft(nc,0.25.^nc,wc)));
alpha = 0.6; w0 = 0.7; nd = 0:160;
Zd = alpha*sin(w0)*exp(-%i*wc);
Zd = Zd ./ (1-2*alpha*cos(w0)*exp(-%i*wc) ...
             + alpha^2*exp(-%i*2*wc));
err_d = max(abs(Zd-finite_dtft(nd,alpha.^nd.*sin(w0*nd),wc)));
// (e): demonstrate failure of negative-index terms to tend to zero.
// This is NOT a finite approximation to an existing DTFT.
m = [1,3,5,7,9]; r = 0.5;
mprintf("4.9(e), |x(-m)| for r=0.5, w0=pi/2:\n");
disp(r.^(-m).*abs(sin(%pi*m/2)));
// Optional changed signal alpha^abs(n)*sin(w0*n), clearly separate.
ne = -160:160;
Bm = (1-alpha^2)./(1-2*alpha*cos(wc-w0)+alpha^2);
Bp = (1-alpha^2)./(1-2*alpha*cos(wc+w0)+alpha^2);
Ze_changed = (Bm-Bp)/(2*%i);
err_e_changed = max(abs(Ze_changed ...
    -finite_dtft(ne,alpha.^abs(ne).*sin(w0*ne),wc)));
Rf = 2*ones(1,length(wc)); If = zeros(1,length(wc));
for v = 1:4
    Rf = Rf + 4*cos(v*wc);
    If = If + v*sin(v*wc);
end
err_f = max(abs(Rf+%i*If-finite_dtft(nf,2-0.5*nf,wc)));
Zg = -2*%i*(sin(wc)+2*sin(2*wc));
err_g = max(abs(Zg-finite_dtft(ng,ng,wc)));
err_h = 0;
for M = 0:5
    A = 1.2; nh = -M:M;
    Zh = A*((sin((M+1)*wc/2)./sin(wc/2)).^2 ...
            + M*sin((2*M+1)*wc/2)./sin(wc/2));
    xh = A*(2*M+1-abs(nh));
    err_h = max(err_h,max(abs(Zh-finite_dtft(nh,xh,wc))));
end
errs = [err_a,err_b,err_c,err_d,err_f,err_g,err_h];
if max(errs) > 1d-9 | err_e_changed > 1d-9 then
    error("A DTFT verification failed.");
end
mprintf("Errors for (a),(b),(c),(d),(f),(g),(h):\n"); disp(errs);
mprintf("Optional CHANGED signal in (e), error: %.3e\n",err_e_changed);

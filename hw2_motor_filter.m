%% KOM3530 DSP - Homework II : lowpass filtering of a DC-motor encoder speed signal
% Data : data/squarewave_motorB.csv (created by prepare_data.m from the Mendeley
%        dataset doi:10.17632/2rkpsss6fd.2, CC BY 4.0)
% Needs: MATLAB R2024b + Signal Processing Toolbox
clear; close all; clc;
if ~isfolder('figures'), mkdir('figures'); end
fid = fopen('results.txt', 'w');
c = onCleanup(@() fclose(fid));
set(groot, 'defaultAxesFontSize', 10, 'defaultLineLineWidth', 1, 'defaultFigureVisible', 'off');

%% 1) System and data
CPR = 1800;            % encoder pulses per motor revolution (OMRON E6B2-CWZ6C, rising edges)
NG  = 17;              % worm-gear reduction ratio, speed is given at the output shaft
fs  = 100;  Ts = 1/fs; % nominal sampling of the Arduino logger
K   = 60/(CPR*NG*Ts);  % rpm per encoder count per sample  (one count = speed resolution)
D   = readtable(fullfile('data','squarewave_motorB.csv'));
R   = max(D.run);
say(fid, 'Speed resolution of one encoder count per 10 ms: K = %.4f rpm\n', K);

%% 2a) Sampling checks: time axis, fs, missing samples
dt  = []; nmiss = 0;
for r = 1:R
    tr = D.time_s(D.run == r);
    d  = diff(tr);  dt = [dt; d]; %#ok<AGROW>
    nmiss = nmiss + sum(round(d/Ts) - 1 > 0);
end
say(fid, 'Runs: %d, samples per run: %d, duration %.2f s\n', R, sum(D.run==1), sum(D.run==1)*Ts);
say(fid, 'dt: mean %.5f s, median %.5f s, min %.5f s, max %.5f s -> fs = %.2f Hz\n', ...
    mean(dt), median(dt), min(dt), max(dt), 1/median(dt));
say(fid, 'Intervals that deviate from 10 ms by > 0.5 ms: %d of %d, missing samples: %d, NaN: %d\n', ...
    sum(abs(dt-Ts) > 5e-4), numel(dt), nmiss, sum(isnan(D.velocity_rpm)));

%% 2b) Speed computed from the encoder position (backward difference)
% v[n] = K * (c[n-1] - c[n])   (counter decreases for clockwise = positive speed)
v = zeros(height(D),1);
for r = 1:R
    i = find(D.run == r);
    cr = D.encoderCount(i);
    v(i) = K * [0; -diff(cr)];
end
say(fid, 'max |v_from_counts - logged Velocity| = %.3f rpm\n', max(abs(v - D.velocity_rpm)));
D.v = v;

% one run for the time plots
i1 = D.run == 1;  t1 = D.time_s(i1) - D.time_s(find(i1,1));  v1 = D.v(i1);  p1 = D.pwm(i1);  s1 = D.motorStatus(i1);
cmd = p1/255 .* (s1==1) - p1/255 .* (s1==2);          % signed duty cycle

fig = figure('Position',[0 0 900 520]);
subplot(2,1,1); plot(t1, cmd*100, 'k'); grid on; ylabel('PWM duty (%)'); ylim([-110 110]);
title('Input: signed PWM duty cycle (run 1)');
subplot(2,1,2); plot(t1, v1, 'b'); grid on; xlabel('t (s)'); ylabel('\omega (rpm)');
title('Measured output-shaft speed from encoder counts (run 1)');
exportgraphics(fig, fullfile('figures','f1_time.png'), 'Resolution', 150);

% zoom on the two plateaus
wp = t1 > 1.4 & t1 < 1.9;   wn = t1 > 3.4 & t1 < 3.9;
fig = figure('Position',[0 0 900 330]);
subplot(1,2,1); plot(t1(wp), v1(wp), '.-'); grid on; xlabel('t (s)'); ylabel('\omega (rpm)'); title('CW plateau (+)');
subplot(1,2,2); plot(t1(wn), v1(wn), '.-'); grid on; xlabel('t (s)'); ylabel('\omega (rpm)'); title('CCW plateau (-)');
exportgraphics(fig, fullfile('figures','f2_zoom.png'), 'Resolution', 150);

%% 2c) Mean removal and Welch PSD (averaged over the 10 runs)
Lw = 256; win = hann(Lw, 'periodic'); nov = Lw/2; nfft = 1024;
Pall = 0;
for r = 1:R
    x = D.v(D.run == r);  x = x - mean(x);
    [P, F] = pwelch(x, win, nov, nfft, fs);
    Pall = Pall + P/R;
end
say(fid, 'Welch: Hann window, L = %d (%.2f s), 50%% overlap, NFFT = %d, bin = %.3f Hz, 10 runs averaged\n', ...
    Lw, Lw*Ts, nfft, fs/nfft);

% plateau-only spectra: what is "noise" and where does it live
segP = []; segN = [];
for r = 1:R
    i = find(D.run == r);  tr = D.time_s(i) - D.time_s(i(1));  vr = D.v(i);
    for k = 0:2   % CW plateaus start at 1, 5, 9 s ; CCW at 3, 7 s
        w = tr > 1+4*k+0.3 & tr < 1+4*k+0.98;  if any(w), segP = [segP, vr(w) - mean(vr(w))]; end %#ok<AGROW>
        w = tr > 3+4*k+0.3 & tr < 3+4*k+0.98;  if any(w), segN = [segN, vr(w) - mean(vr(w))]; end %#ok<AGROW>
    end
end
Lp = size(segP,1);
[PP, FP] = pwelch(segP(:), hann(64,'periodic'), 32, 256, fs);
[PN, ~ ] = pwelch(segN(:), hann(64,'periodic'), 32, 256, fs);
say(fid, 'Plateau segments: %d CW, %d CCW, %d samples each\n', size(segP,2), size(segN,2), Lp);
say(fid, 'CW  plateau ripple: std %.2f rpm, peak-to-peak %.1f rpm\n', mean(std(segP)), mean(max(segP)-min(segP)));
say(fid, 'CCW plateau ripple: std %.2f rpm, peak-to-peak %.1f rpm\n', mean(std(segN)), mean(max(segN)-min(segN)));
[~, im] = max(PN);  say(fid, 'CCW ripple peak at %.1f Hz\n', FP(im));
for b = [0 5; 5 10; 10 15; 15 20; 20 30; 30 35; 35 42; 42 50]'
    w = FP >= b(1) & FP < b(2);
    say(fid, '  band %2d-%2d Hz: CW %.3f rpm^2, CCW %.3f rpm^2\n', b(1), b(2), trapz(FP(w),PP(w)), trapz(FP(w),PN(w)));
end

% where is the signal energy?  cumulative energy of the (zero-mean) run spectrum
E = cumtrapz(F, Pall) / trapz(F, Pall);
for q = [0.90 0.95 0.99 0.995 0.999]
    say(fid, '  %.1f %% of the speed-signal power lies below %.2f Hz\n', 100*q, F(find(E >= q, 1)));
end

% motor dynamics: first-order fit of the CW step (time constant)
ton = t1(find(cmd > 0, 1));  vss = mean(v1(t1 > 1.5 & t1 < 1.95));
tau    = crossing(t1, v1/vss, 1-exp(-1), ton) - ton;
tr1090 = crossing(t1, v1/vss, 0.9, ton) - crossing(t1, v1/vss, 0.1, ton);
say(fid, 'CW step: steady speed %.1f rpm, 63%% time constant tau ~ %.0f ms, 10-90%% rise %.0f ms, f_3dB = 1/(2 pi tau) = %.1f Hz\n', ...
    vss, tau*1e3, tr1090*1e3, 1/(2*pi*tau));

fig = figure('Position',[0 0 900 600]);
subplot(2,1,1); plot(F, 10*log10(Pall), 'b'); grid on; xlim([0 50]);
xlabel('f (Hz)'); ylabel('PSD (dB rpm^2/Hz)'); title('Welch PSD of the speed signal (mean removed, 10 runs)');
subplot(2,1,2); plot(FP, 10*log10(PP), 'b', FP, 10*log10(PN), 'r'); grid on; xlim([0 50]);
xlabel('f (Hz)'); ylabel('PSD (dB rpm^2/Hz)'); legend('CW plateaus', 'CCW plateaus', 'Location', 'northwest');
title('Welch PSD of the constant-speed plateaus (Hann 64, 50 % overlap)');
exportgraphics(fig, fullfile('figures','f3_psd.png'), 'Resolution', 150);

%% 2d) Specification mask
fp = 8;    Ap = 1;     % passband edge (Hz) and max. passband loss (dB)
fst = 30;  As = 35;    % stopband edge (Hz) and min. stopband attenuation (dB)
wp = 2*pi*fp/fs;  wst = 2*pi*fst/fs;               % normalised frequencies (rad/sample)
say(fid, '\nMask: fp = %g Hz (w_p = %.2f pi), Ap = %g dB, fs_stop = %g Hz (w_s = %.2f pi), As = %g dB\n', ...
    fp, wp/pi, Ap, fst, wst/pi, As);
say(fid, 'Ripple-to-resolution ratio: 20log10(%.2f/%.3f) = %.1f dB\n', mean(std(segN)), K, 20*log10(mean(std(segN))/K));

%% 3) IIR: Butterworth + bilinear transform with prewarping (T = 1), seven-step procedure
ApL = 10^(-Ap/20);  AsL = 10^(-As/20);                      % gains at the band edges (linear)
say(fid, '\nIIR step 1: bilinear transform, T = 1.  Linear gains: A_p = %.4f, A_s = %.4f\n', ApL, AsL);
Wp = 2*tan(wp/2);  Ws = 2*tan(wst/2);                       % step 2: prewarped analog edges
Nexact = 0.5*log10((1/AsL^2-1)/(1/ApL^2-1)) / log10(Ws/Wp); % step 3
N  = ceil(Nexact);
Wc = Wp / (1/ApL^2-1)^(1/(2*N));                            % step 4: passband edge met exactly
wc = 2*atan(Wc/2);
say(fid, 'IIR: Omega_p = %.4f, Omega_s = %.4f, ratio = %.4f, N_exact = %.3f -> N = %d, Omega_c = %.4f (w_c = %.4f pi, f_c = %.2f Hz)\n', ...
    Wp, Ws, Ws/Wp, Nexact, N, Wc, wc/pi, wc/pi*fs/2);
say(fid, '     stopband check: |H(Omega_s)| = %.1f dB\n', -10*log10(1 + (Ws/Wc)^(2*N)));
% step 5: Ha(s) = Wc/(s+Wc) * Wc^2/(s^2 + b1 Wc s + Wc^2),  b_k = 2 sin((2k-1) pi/(2N))
bk = 2*sin((2*(1:floor(N/2))-1)*pi/(2*N));
say(fid, '     b_k = %s\n', num2str(bk, '%.4f '));
pk = Wc * exp(1j*pi*(2*(1:N)+N-1)/(2*N));
say(fid, '     analog poles: %s\n', num2str(pk, '%.4f  '));
% step 6, bilinear s = 2(1-z^-1)/(1+z^-1):  den = 4 + 2a + b,  with a = b1*Wc, b = Wc^2
a = bk(1)*Wc;  b = Wc^2;  d0 = 4 + 2*a + b;
bS = b/d0 * [1 2 1];
aS = [1, (2*b - 8)/d0, (4 - 2*a + b)/d0];
say(fid, '     2nd-order section: b = [%.5f %.5f %.5f], a = [1 %.5f %.5f]\n', bS, aS(2:3));
pS = roots(aS);
say(fid, '     section poles: %.4f +/- j%.4f  (|p| = %.4f)\n', real(pS(1)), abs(imag(pS(1))), abs(pS(1)));
% first-order section by hand: Ha1(s) = Wc/(s + Wc)
d1 = 2 + Wc;  b1 = Wc/d1*[1 1];  a1 = [1, (Wc-2)/d1];
say(fid, '     1st-order section: b = [%.5f %.5f], a = [1 %.5f]\n', b1, a1(2));
bI = conv(bS, b1);  aI = conv(aS, a1);
[bM, aM] = butter(N, wc/pi);                               % MATLAB check (prewarps internally)
say(fid, '     max coefficient difference hand vs butter(): %.2e\n', max(abs([bI-bM, aI-aM])));

nf = 4096;
[HI, wI] = freqz(bI, aI, nf);   fI = wI/pi*fs/2;
gdI = grpdelay(bI, aI, nf);
inP = fI <= fp;  inS = fI >= fst;
say(fid, '     verification: min passband gain %.3f dB (spec -%g), max stopband gain %.1f dB (spec -%g)\n', ...
    min(20*log10(abs(HI(inP)))), Ap, max(20*log10(abs(HI(inS)))), As);
say(fid, '     group delay: %.2f samples at DC, mean %.2f samples (%.1f ms) over 0-fp, max %.2f samples\n', ...
    gdI(1), mean(gdI(inP)), mean(gdI(inP))*Ts*1e3, max(gdI(inP)));

fig = figure('Position',[0 0 900 750]);
subplot(3,1,1); plot(fI, 20*log10(abs(HI)), 'b'); hold on; maskplot(fp, Ap, fst, As, fs);
grid on; ylim([-80 5]); ylabel('|H| (dB)'); title(sprintf('IIR Butterworth N = %d, f_c = %.2f Hz', N, wc/pi*fs/2));
subplot(3,1,2); plot(fI, unwrap(angle(HI))*180/pi, 'b'); grid on; ylabel('phase (deg)');
subplot(3,1,3); plot(fI, gdI*Ts*1e3, 'b'); grid on; ylabel('group delay (ms)'); xlabel('f (Hz)');
exportgraphics(fig, fullfile('figures','f4_iir.png'), 'Resolution', 150);
fig = figure('Position',[0 0 420 400]); zplane(bI, aI); title('IIR poles and zeros');
exportgraphics(fig, fullfile('figures','f5_iir_pz.png'), 'Resolution', 150);

%% 4) FIR: window method
dw = wst - wp;  wcF = (wp + wst)/2;
% window table (length M): rectangular 21 dB 1.8pi/M, Hann 44 dB 6.2pi/M, Hamming 53 dB 6.6pi/M, Blackman 75 dB 11pi/M
M0 = 6.2*pi/dw;
M  = ceil(M0);  if mod(M,2) == 0, M = M + 1; end          % odd length -> type I, integer delay (M-1)/2
while true
    n  = (0:M-1)';  m0 = (M-1)/2;
    wH = 0.5 - 0.5*cos(2*pi*n/(M-1));                     % Hann, 0 <= n <= M-1
    hd = wcF/pi * sinc(wcF/pi*(n - m0));                  % ideal lowpass centred at (M-1)/2
    hF = hd .* wH;
    [HF, wF] = freqz(hF, 1, nf);  fF = wF/pi*fs/2;
    okP = min(20*log10(abs(HF(inP)))) >= -Ap;  okS = max(20*log10(abs(HF(inS)))) <= -As;
    say(fid, '\nFIR try M = %d: min passband %.3f dB, max stopband %.1f dB\n', M, min(20*log10(abs(HF(inP)))), max(20*log10(abs(HF(inS)))));
    if okP && okS, break; end
    M = M + 2;                                            % keep the length odd
end
say(fid, 'FIR: dw = %.2f pi, w_c = %.2f pi (%.1f Hz), Hann -> M >= 6.2pi/dw = %.2f -> M = %d\n', ...
    dw/pi, wcF/pi, wcF/pi*fs/2, M0, M);
say(fid, '     w[n] = %s\n', num2str(wH.', '%.4f '));
say(fid, '     h[n] = %s\n', num2str(hF.', '%.5f '));
say(fid, '     sum h = %.4f (DC gain %.3f dB)\n', sum(hF), 20*log10(sum(hF)));
say(fid, '     verification: min passband gain %.3f dB, max stopband gain %.1f dB, delay (M-1)/2 = %g samples = %.0f ms\n', ...
    min(20*log10(abs(HF(inP)))), max(20*log10(abs(HF(inS)))), m0, m0*Ts*1e3);
say(fid, '     -6 dB frequency %.1f Hz\n', fF(find(20*log10(abs(HF)) < -6, 1)));

fig = figure('Position',[0 0 900 750]);
subplot(3,1,1); stem(n, hF, 'filled'); grid on; xlabel('n'); ylabel('h[n]'); title(sprintf('FIR, Hann window, M = %d', M));
subplot(3,1,2); plot(fF, 20*log10(abs(HF)), 'r'); hold on; maskplot(fp, Ap, fst, As, fs);
grid on; ylim([-80 5]); ylabel('|H| (dB)');
subplot(3,1,3); plot(fF, unwrap(angle(HF))*180/pi, 'r'); grid on; ylabel('phase (deg)'); xlabel('f (Hz)');
exportgraphics(fig, fullfile('figures','f6_fir.png'), 'Resolution', 150);

%% 5) Apply causally and compare
D.vI = zeros(height(D),1);  D.vF = zeros(height(D),1);
for r = 1:R
    i = D.run == r;
    D.vI(i) = filter(bI, aI, D.v(i));       % motor is at rest at the start -> zero initial state
    D.vF(i) = filter(hF, 1,  D.v(i));
end
% PSD before / after and noise power above the stopband edge
[P0, P1, P2] = deal(0);
for r = 1:R
    i = D.run == r;
    [p0, F] = pwelch(D.v(i)  - mean(D.v(i)),  win, nov, nfft, fs);
    p1      = pwelch(D.vI(i) - mean(D.vI(i)), win, nov, nfft, fs);
    p2      = pwelch(D.vF(i) - mean(D.vF(i)), win, nov, nfft, fs);
    P0 = P0 + p0/R;  P1 = P1 + p1/R;  P2 = P2 + p2/R;
end
band = F >= fst;
say(fid, '\nNoise power above %g Hz: raw %.3f rpm^2, IIR %.5f, FIR %.5f -> reduction IIR %.1f dB, FIR %.1f dB\n', ...
    fst, trapz(F(band),P0(band)), trapz(F(band),P1(band)), trapz(F(band),P2(band)), ...
    10*log10(trapz(F(band),P0(band))/trapz(F(band),P1(band))), 10*log10(trapz(F(band),P0(band))/trapz(F(band),P2(band))));

% CCW plateau ripple after filtering (skip the first 0.3 s after the step)
[sr, sI, sF] = deal([]);
for r = 1:R
    i = find(D.run == r);  tr = D.time_s(i) - D.time_s(i(1));
    for k = 0:1
        w = tr > 3+4*k+0.3 & tr < 3+4*k+0.98;
        sr(end+1) = std(D.v(i(w)));  sI(end+1) = std(D.vI(i(w)));  sF(end+1) = std(D.vF(i(w))); %#ok<AGROW>
    end
end
say(fid, 'CCW plateau ripple std: raw %.2f rpm, IIR %.2f rpm, FIR %.2f rpm (%.1f dB / %.1f dB)\n', ...
    mean(sr), mean(sI), mean(sF), 20*log10(mean(sr)/mean(sI)), 20*log10(mean(sr)/mean(sF)));

% step edge distortion on the CW step of every run
[tr0, trI, trF, os0, osI, osF] = deal(zeros(R,1));  t50 = zeros(R,2);
for r = 1:R
    i = find(D.run == r);  tr = D.time_s(i) - D.time_s(i(1));
    cmdr = D.pwm(i) .* (D.motorStatus(i) == 1);
    ton  = tr(find(cmdr > 0, 1));
    vs   = mean(D.v(i(tr > 1.5 & tr < 1.95)));
    y0 = D.v(i)/vs;  yI = D.vI(i)/vs;  yF = D.vF(i)/vs;
    tr0(r) = crossing(tr, y0, 0.9, ton) - crossing(tr, y0, 0.1, ton);
    trI(r) = crossing(tr, yI, 0.9, ton) - crossing(tr, yI, 0.1, ton);
    trF(r) = crossing(tr, yF, 0.9, ton) - crossing(tr, yF, 0.1, ton);
    t50(r,1) = crossing(tr, yI, 0.5, ton) - crossing(tr, y0, 0.5, ton);
    t50(r,2) = crossing(tr, yF, 0.5, ton) - crossing(tr, y0, 0.5, ton);
    w = tr > ton & tr < ton + 0.5;
    os0(r) = 100*(max(y0(w)) - 1);  osI(r) = 100*(max(yI(w)) - 1);  osF(r) = 100*(max(yF(w)) - 1);
end
say(fid, 'CW step 10-90%% rise: raw %.1f ms, IIR %.1f ms, FIR %.1f ms\n', mean(tr0)*1e3, mean(trI)*1e3, mean(trF)*1e3);
say(fid, 'CW step 50%% crossing shift: IIR %.1f ms, FIR %.1f ms\n', mean(t50(:,1))*1e3, mean(t50(:,2))*1e3);
say(fid, 'CW step overshoot: raw %.2f %%, IIR %.2f %%, FIR %.2f %%\n', mean(os0), mean(osI), mean(osF));

% cost
say(fid, 'Multiplications per sample: IIR direct form %d (cascade SOS+1st order %d), FIR %d (%d with symmetry)\n', ...
    (N+1)+N, 5+3, nnz(hF), (nnz(hF)+1)/2);          % the two zero end taps of the Hann window need no multiply
say(fid, 'Delay: IIR %.1f ms (mean group delay in passband), FIR %.1f ms (constant)\n', mean(gdI(inP))*Ts*1e3, m0*Ts*1e3);

% figures: before/after in time and frequency
i1 = D.run == 1;
fig = figure('Position',[0 0 900 700]);
subplot(3,1,1); plot(t1, D.v(i1), 'Color', [.6 .6 .6]); hold on; plot(t1, D.vI(i1), 'b', t1, D.vF(i1), 'r');
grid on; ylabel('\omega (rpm)'); legend('raw', 'IIR', 'FIR', 'Location', 'northeast'); title('Run 1: raw and filtered speed');
subplot(3,2,3); plot(t1, D.v(i1), '.-', 'Color', [.6 .6 .6]); hold on; plot(t1, D.vI(i1), 'b', t1, D.vF(i1), 'r');
grid on; xlim([0.95 1.25]); xlabel('t (s)'); ylabel('\omega (rpm)'); title('CW step edge');
subplot(3,2,4); plot(t1, D.v(i1), '.-', 'Color', [.6 .6 .6]); hold on; plot(t1, D.vI(i1), 'b', t1, D.vF(i1), 'r');
grid on; xlim([3.3 3.8]); xlabel('t (s)'); ylabel('\omega (rpm)'); title('CCW plateau');
subplot(3,1,3); plot(F, 10*log10(P0), 'Color', [.6 .6 .6]); hold on; plot(F, 10*log10(P1), 'b', F, 10*log10(P2), 'r');
xline(fp, 'k--'); xline(fst, 'k--'); grid on; xlabel('f (Hz)'); ylabel('PSD (dB rpm^2/Hz)'); legend('raw', 'IIR', 'FIR');
title('Welch PSD before and after filtering (10 runs)');
exportgraphics(fig, fullfile('figures','f7_compare.png'), 'Resolution', 150);

%% ---------------------------------------------------------------------------
function say(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end

function maskplot(fp, Ap, fst, As, fs)
% draw the specification mask on the current magnitude axes
plot([0 fp], -Ap*[1 1], 'k--', [fp fp], [-Ap -80], 'k--', [fst fs/2], -As*[1 1], 'k--', [fst fst], [-As 5], 'k--');
xlim([0 fs/2]);
end

function tc = crossing(t, y, level, tstart)
% first time after tstart at which y rises through level (linear interpolation)
k = find(t >= tstart & y >= level, 1);
tc = t(k-1) + (level - y(k-1)) / (y(k) - y(k-1)) * (t(k) - t(k-1));
end

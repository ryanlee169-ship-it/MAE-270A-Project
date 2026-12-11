clear; close all; clc
load random_u1.mat;  y11 = y1; y21 = y2; u11 = u1;
load random_u2.mat;  y12 = y1; y22 = y2; u22 = u2;
load random_u3.mat;  y13 = y1; y23 = y2; u33 = u3;

ts = 1/50; % sample period in seconds
fs = 1/ts; % sample rate in hertz
nfft = 250; % sub-record length nfft/fs = 5 seconds
win = hamming(nfft); % use Hamming data tapering window
fnyq = fs/2;
%%
%-------------------Task 1-------------------
%auto-spectra
[Su1u1,f] = cpsd(u11,u11,win,[],nfft,fs,'twosided'); % auto-spectral density of u1
[Su2u2,~] = cpsd(u22,u22,win,[],nfft,fs,'twosided'); % auto-spectral density of u2
[Su3u3,~] = cpsd(u33,u33,win,[],nfft,fs,'twosided'); % auto-spectral density of u3
%cross-spectra
[Su2u1,~] = cpsd(u22,u11,win,[],nfft,fs,'twosided'); % cross-spectral density of u2 and u1
[Su3u1,~] = cpsd(u33,u11,win,[],nfft,fs,'twosided'); % cross-spectral density of u3 and u2
[Su3u2,~] = cpsd(u33,u22,win,[],nfft,fs,'twosided'); % cross-spectral density of u3 and u2
%output
[Sy1u1,~] = cpsd(y11,u11,win,[],nfft,fs,'twosided'); % cross-spectral density of y1 and u1
[Sy2u1,~] = cpsd(y21,u11,win,[],nfft,fs,'twosided'); % cross-spectral density of y2 and u1
[Sy1u2,~] = cpsd(y12,u22,win,[],nfft,fs,'twosided'); % cross-spectral density of y1 and u2
[Sy2u2,~] = cpsd(y22,u22,win,[],nfft,fs,'twosided'); % cross-spectral density of y2 and u2
[Sy1u3,~] = cpsd(y13,u33,win,[],nfft,fs,'twosided'); % cross-spectral density of y1 and u3
[Sy2u3,~] = cpsd(y23,u33,win,[],nfft,fs,'twosided'); % cross-spectral density of y2 and u3

%plot of all 6 power spectras
figure(1);
loglog(f, abs(Su1u1), 'b-',  'LineWidth', 1.2); hold on;
loglog(f, abs(Su2u2), 'r-',  'LineWidth', 1.2);
loglog(f, abs(Su3u3), 'g-',  'LineWidth', 1.2);
loglog(f, abs(Su2u1), 'c--', 'LineWidth', 1.0);
loglog(f, abs(Su3u1), 'm--', 'LineWidth', 1.0);
loglog(f, abs(Su3u2), 'k--', 'LineWidth', 1.0);
hold off; grid on;
axis([0.1 fnyq 1e-5 1e-2]);
xlabel('Frequency (Hz)');
ylabel('Power Spectral Density (V^2/Hz)');
title('Task #1: Input Auto-Spectra and Cross-Spectra');
legend('S_{u1u1}', 'S_{u2u2}', 'S_{u3u3}', ...
       '|S_{u2u1}|', '|S_{u3u1}|', '|S_{u3u2}|', ...
       'Location', 'southwest');
exportgraphics(gcf, '6_Power_Spectras.png', 'Resolution', 300);

%mean square value of input sequence
ms_1 = mean(u11.^2);
ms_2 = mean(u22.^2);
ms_3 = mean(u33.^2);
%mean times frequency of auto-spectra
msf_11 = fs*mean(Su1u1);
msf_22 = fs*mean(Su2u2);
msf_33 = fs*mean(Su3u3);

%frequency responses
H11 = Sy1u1./Su1u1;     H21 = Sy2u1./Su1u1; %for u1
H12 = Sy1u2./Su2u2;     H22 = Sy2u2./Su2u2; %for u2
H13 = Sy1u3./Su3u3;     H23 = Sy2u3./Su3u3; %for u3

%Response to Input u1: H11 and H21
figure(2);
loglog(f, abs(H11), 'b-', f, abs(H21), 'r-', 'LineWidth', 1.2);
grid on; axis([0.1 fnyq 1e-3 1e2]);
xlabel('Frequency (Hz)'); ylabel('Magnitude');
title('Empirical Frequency Response Magnitude (Input u_1)');
legend('|H_{11}| (y_1/u_1)', '|H_{21}| (y_2/u_1)', 'Location', 'southwest');
exportgraphics(gcf, 'H11_H21_mag.png', 'Resolution', 300);

figure(3);
semilogx(f, angle(H11)*180/pi, 'b-', f, angle(H21)*180/pi, 'r-', 'LineWidth', 1.2);
grid on; axis([0.1 fnyq -200 200]);
xlabel('Frequency (Hz)'); ylabel('Phase (degrees)');
title('Empirical Frequency Response Phase (Input u_1)');
legend('\angle H_{11}', '\angle H_{21}', 'Location', 'southwest');
exportgraphics(gcf, 'H11_H21_phase.png', 'Resolution', 300);

%Response to Input u2: H12 and H22
figure(4);
loglog(f, abs(H12), 'b-', f, abs(H22), 'r-', 'LineWidth', 1.2);
grid on; axis([0.1 fnyq 1e-3 1e2]);
xlabel('Frequency (Hz)'); ylabel('Magnitude');
title('Empirical Frequency Response Magnitude (Input u_2)');
legend('|H_{12}| (y_1/u_2)', '|H_{22}| (y_2/u_2)', 'Location', 'southwest');
exportgraphics(gcf, 'H12_H22_mag.png', 'Resolution', 300);

figure(5);
semilogx(f, angle(H12)*180/pi, 'b-', f, angle(H22)*180/pi, 'r-', 'LineWidth', 1.2);
grid on; axis([0.1 fnyq -200 200]);
xlabel('Frequency (Hz)'); ylabel('Phase (degrees)');
title('Empirical Frequency Response Phase (Input u_2)');
legend('\angle H_{12}', '\angle H_{22}', 'Location', 'southwest');
exportgraphics(gcf, 'H12_H22_phase.png', 'Resolution', 300);

%Response to Input u3: H13 and H23
figure(6);
loglog(f, abs(H13), 'b-', f, abs(H23), 'r-', 'LineWidth', 1.2);
grid on; axis([0.1 fnyq 1e-3 1e2]);
xlabel('Frequency (Hz)'); ylabel('Magnitude');
title('Empirical Frequency Response Magnitude (Input u_3)');
legend('|H_{13}| (y_1/u_3)', '|H_{23}| (y_2/u_3)', 'Location', 'southwest');
exportgraphics(gcf, 'H13_H23_mag.png', 'Resolution', 300);

figure(7);
semilogx(f, angle(H13)*180/pi, 'b-', f, angle(H23)*180/pi, 'r-', 'LineWidth', 1.2);
grid on; axis([0.1 fnyq -200 200]);
xlabel('Frequency (Hz)'); ylabel('Phase (degrees)');
title('Empirical Frequency Response Phase (Input u_3)');
legend('\angle H_{13}', '\angle H_{23}', 'Location', 'southwest');
exportgraphics(gcf, 'H13_H23_phase.png', 'Resolution', 300);
%%
% -------------------Task 2-------------------
%Pulse responses
h11 = real(ifft(H11));      h21 = real(ifft(H21)); %for u1
h12 = real(ifft(H12));      h22 = real(ifft(H22)); %for u2
h13 = real(ifft(H13));      h23 = real(ifft(H23)); %for u3
t = [0:nfft-1]*ts;
%plots of pulse responses
figure(8); %u1
subplot(211); plot(t, h11, 'b-', 'LineWidth', 1.2); axis([0 3 -2 3]); grid on
ylabel('h_{11}'); title('Pulse response estimates (Input u_1)');
subplot(212); plot(t, h21, 'r-', 'LineWidth', 1.2); axis([0 3 -2 3]); grid on
ylabel('h_{21}'); xlabel('Time (s)')
exportgraphics(gcf, 'ul_pulse.png', 'Resolution', 300);

figure(9); %u2
subplot(211); plot(t, h12, 'b-', 'LineWidth', 1.2); axis([0 3 -2 3]); grid on
ylabel('h_{12}'); title('Pulse response estimates (Input u_2)');
subplot(212); plot(t, h22, 'r-', 'LineWidth', 1.2); axis([0 3 -2 3]); grid on
ylabel('h_{22}'); xlabel('Time (s)')
exportgraphics(gcf, 'u2_pulse.png', 'Resolution', 300);

figure(10); %u3
subplot(211); plot(t, h13, 'b-', 'LineWidth', 1.2); axis([0 3 -2 3]); grid on
ylabel('h_{13}'); title('Pulse response estimates (Input u_3)');
subplot(212); plot(t, h23, 'r-', 'LineWidth', 1.2); axis([0 3 -2 3]); grid on
ylabel('h_{23}'); xlabel('Time (s)')
exportgraphics(gcf, 'u3_pulse.png', 'Resolution', 300);

%pulse responses of the MIMO
h = zeros(2, 3, nfft);
h(1,1,:) = h11; h(2,1,:) = h21;
h(1,2,:) = h12; h(2,2,:) = h22;
h(1,3,:) = h13; h(2,3,:) = h23;

%%
% -------------------Task 3-------------------
%h matrix dimensions
m = 2;
q = 3;
%matrix size
n = 25;

%construct M25
M25 = zeros(m*n, q*n);
M25_tilde = zeros(m*n, q*n);

for i = 1:n
    for j = 1:n
        r_idx = (i - 1)*m + (1:m); % 2 rows for block row i
        c_idx = (j - 1)*q + (1:q); % 3 cols for block col j
        M25(r_idx, c_idx)       = h(:, :, i + j); % h[1] ... h[49]
        M25_tilde(r_idx, c_idx) = h(:, :, i + j + 1);     % h[2] ... h[50]
    end
end

%calculate singular values
[U, S, V] = svd(M25);
sing_vals = diag(S);

figure(11);
semilogy(1:20, sing_vals(1:20), 'b*', 'MarkerSize', 7, 'LineWidth', .8);
grid on;
axis([0 20 1e-3 1e2]);
xlabel('Singular value index');
ylabel('Singular value');
title('First 20 Singular Values of M_{25}');
legend('n = 25', 'Location', 'northeast');
exportgraphics(gcf, 'M25_singular_values.png', 'Resolution', 300);

%compute models from M25
orders = [7, 8, 10, 16];
models = struct();
max_eig = zeros(1,length(orders));

for idx = 1:length(orders)
    ns = orders(idx);

    %truncate SVD matrices to rank ns
    U1 = U(:, 1:ns);
    S1 = S(1:ns, 1:ns);
    V1 = V(:, 1:ns);

    %factorization
    L = U1;
    R = S1 * V1';

    %solve for A, B, C
    C_mod = L(1:m, :);
    B_mod = R(:, 1:q);
    A_mod = U1' * M25_tilde * (V1 / S1);

    % Compute max eigenvalue
    max_eig(idx) = max(abs(eig(A_mod)));

    % Save models
    models(idx).ns = ns;
    models(idx).A  = A_mod;
    models(idx).B  = B_mod;
    models(idx).C  = C_mod;
end
disp(table(orders', max_eig', 'VariableNames',{'Orders', 'Max_Eig'}))

% 3.2
figure_num = 12;
% Loop orders 7, 8, 10
for idx = 1:3
    I_ns = eye(models(idx).ns);

    % Model pulse response
    h_mod = zeros(m, q, nfft);
    Ak = I_ns;

    % Obtain h_mod A B C over time
    for k = 2:nfft
        h_mod(:, :, k) = models(idx).C * Ak * models(idx).B;
        Ak = Ak * models(idx).A; % A^k
    end

    % plot of order 7, 8, 10 (using 1:q)
    for j = 1:q
        % plot h1q with model
        figure(figure_num)
        subplot(211);
        plot(t, squeeze(h(1, j, :)), 'b-', t, squeeze(h_mod(1, j, :)), 'r--', 'LineWidth', 1.2);
        axis([0 3 -2 3]); grid on;
        ylabel(sprintf('h_{1%d}', j));
        title(sprintf('Pulse Response Comparison (n_s = %d, Input u_%d)', models(idx).ns, j));
        legend('Empirical', sprintf('Model (n_s=%d)', models(idx).ns), 'Location', 'northeast');
        
       
        %plot h2q with model
        subplot(212);
        plot(t, squeeze(h(2, j, :)), 'b-', t, squeeze(h_mod(2, j, :)), 'r--', 'LineWidth', 1.2);
        axis([0 3 -2 3]); grid on;
        ylabel(sprintf('h_{2%d}', j)); xlabel('Time (s)');
        legend('Empirical', sprintf('Model (n_s=%d)', models(idx).ns), 'Location', 'northeast');
        figure_num= figure_num+1;

        exportgraphics(gcf, sprintf('h_order%d_u%d.png', models(idx).ns, j), 'Resolution', 300);
    end
end

% 3.3
% Group frequency responses for looping
H_emp = {H11, H12, H13; H21, H22, H23};

% Frequency grid [0, fnyq]
f_mod = linspace(0, fnyq, 1000);
w = 2 * pi * f_mod;

figure_num = 21;
for idx = 1:3
    I_ns = eye(models(idx).ns);
    H_mod = zeros(m, q, length(w));
    for k = 1:length(w)
        H_mod(:, :, k) = models(idx).C * ((exp(1j * w(k) * ts) * I_ns - models(idx).A) \ models(idx).B);
    end
    
    %loop over inputs
    for j = 1:q

        % Magnitude comparison
        figure(figure_num);
        loglog(f, abs(H_emp{1, j}), 'b-', f_mod, abs(squeeze(H_mod(1, j, :))), 'c--', ...
            f, abs(H_emp{2, j}), 'r-', f_mod, abs(squeeze(H_mod(2, j, :))), 'm--', 'LineWidth', 1.2);
        grid on; axis([0.1 fnyq 1e-3 1e2]);
        xlabel('Frequency (Hz)'); ylabel('Magnitude');
        title(sprintf('Frequency Response Magnitude (n_s = %d, Input u_%d)', models(idx).ns, j));
        legend(sprintf('Emp |H_{1%d}|', j), sprintf('Mod |H_{1%d}|', j), ...
            sprintf('Emp |H_{2%d}|', j), sprintf('Mod |H_{2%d}|', j), ...
            'Location', 'southwest');
        exportgraphics(gcf, sprintf('H_mag_ns%d_u%d.png', models(idx).ns, j), 'Resolution', 300);

        figure_num = figure_num+1;
        % Phase comparison
        figure(figure_num);
        semilogx(f, angle(H_emp{1, j})*180/pi, 'b-', f_mod, angle(squeeze(H_mod(1, j, :)))*180/pi, 'c--', ...
            f, angle(H_emp{2, j})*180/pi, 'r-', f_mod, angle(squeeze(H_mod(2, j, :)))*180/pi, 'm--', 'LineWidth', 1.2);
        grid on; axis([0.1 fnyq -200 200]);
        xlabel('Frequency (Hz)'); ylabel('Phase (degrees)');
        title(sprintf('Frequency Response Phase (n_s = %d, Input u_%d)', models(idx).ns, j));
        legend(sprintf('Emp \\angle H_{1%d}', j), sprintf('Mod \\angle H_{1%d}', j), ...
            sprintf('Emp \\angle H_{2%d}', j), sprintf('Mod \\angle H_{2%d}', j), ...
            'Location', 'southwest');
        exportgraphics(gcf, sprintf('H_phase_ns%d_u%d.png', models(idx).ns, j), 'Resolution', 300);
        figure_num = figure_num + 1;
    end
end

%%
% -------------------Task 4-------------------
% Pull out the order-8 and order-10 models from the struct
i8  = find([models.ns] == 8);
i10 = find([models.ns] == 10);
A8  = models(i8).A;   B8  = models(i8).B;   C8  = models(i8).C;
A10 = models(i10).A;  B10 = models(i10).B;  C10 = models(i10).C;
%points for the unit circle
th = linspace(0, 2*pi, 400);

%eigenvalue for ns = 8
p8 = eig(A8);
%graph of e-val for ns = 8
figure(12);
plot(cos(th), sin(th), 'k-'); hold on
plot(real(p8), imag(p8), 'bx', 'MarkerSize', 10, 'LineWidth', 1.5);
axis square; grid on; xlim([-1.2 1.2]); ylim([-1.2 1.2]);
xlabel('Real'); ylabel('Imaginary');
title('Eigenvalues of the n_s = 8 model');
legend('unit circle', 'eigenvalues', 'Location', 'southwest');
exportgraphics(gcf, 't4_eig_ns8.png', 'Resolution', 300);

%eigenvalue for ns = 10
p10 = eig(A10);
%extra eigenvalues
d_to8 = zeros(size(p10));
for k = 1:numel(p10)
    d_to8(k) = min(abs(p10(k)-p8));
end
[~, srt] = sort(d_to8, 'descend');
p_extra = p10(srt(1:2));

figure(13);
plot(cos(th), sin(th), 'k-'); hold on
plot(real(p10), imag(p10), 'bx', 'MarkerSize', 10, 'LineWidth', 1.5);
plot(real(p_extra), imag(p_extra), 'rs', 'MarkerSize', 12, 'LineWidth', 1.5);
axis square; grid on; xlim([-1.2 1.2]); ylim([-1.2 1.2]);
xlabel('Real'); ylabel('Imaginary');
title('Eigenvalues of the n_s = 10 model');
legend('unit circle', 'eigenvalues', 'extra eigenvalues', 'Location', 'southwest');
exportgraphics(gcf, 't4_eig_ns10.png', 'Resolution', 300);

% Channel (i,j): output i, input j  ->  C(i,:), B(:,j)
chan_names = {'H_{11}','H_{12}','H_{13}';
              'H_{21}','H_{22}','H_{23}'};
chan_files = {'H11','H12','H13'; 'H21','H22','H23'};

%pole-zero plots for each channel, ns = 8
for i = 1:2
    for j = 1:3
        pz_figure(A8, B8(:,j), C8(i,:), th, ...
            sprintf('n_s = 8: eigenvalues and zeros of %s', chan_names{i,j}));
        exportgraphics(gcf, sprintf('t4_pz_ns8_%s.png', chan_files{i,j}), 'Resolution', 300);
    end
end

%pole-zero plots for each channel, ns = 10
for i = 1:2
    for j = 1:3
        pz_figure(A10, B10(:,j), C10(i,:), th, ...
            sprintf('n_s = 10: eigenvalues and zeros of %s', chan_names{i,j}));
        exportgraphics(gcf, sprintf('t4_pz_ns10_%s.png', chan_files{i,j}), 'Resolution', 300);
    end
end

%local functions used above
function z = siso_zeros(A, B, C)
% Finite transmission zeros of a SISO system (A,B,C,D=0).
% Solves the generalized eigenvalue problem
%   [ A  B ] [x0]       [ I 0 ] [x0]
%   [-C -D ] [w ]  = z  [ 0 0 ] [w ]
ns = size(A,1);
D  = 0;
Mg = [A, B; -C, -D];
Eg = blkdiag(eye(ns), 0);       % singular -> some eigenvalues are Inf
z  = eig(Mg, Eg);
z  = z(isfinite(z));            % ignore the Inf "zeros"
end

function pz_figure(A, B, C, th, ttl)
% Plot eigenvalues (x) and transmission zeros (o) of one SISO channel.
p = eig(A);
z = siso_zeros(A, B, C);
figure;
plot(cos(th), sin(th), 'k-'); hold on
plot(real(p), imag(p), 'bx', 'MarkerSize', 10, 'LineWidth', 1.5);
plot(real(z), imag(z), 'ro', 'MarkerSize', 8,  'LineWidth', 1.5);
axis square; grid on; xlim([-1.2 1.2]); ylim([-1.2 1.2]);
xlabel('Real'); ylabel('Imaginary'); title(ttl);
legend('unit circle', 'eigenvalues', 'zeros', 'Location', 'southwest');
end

%%
% -------------------Task 5-------------------
% (Place this section ABOVE the local functions at the bottom of the file.)

% ---- 5.1 Discrete-time eigenvalues -> continuous-time equivalents ----
% lambda_d = exp(lambda_c*ts)  =>  lambda_c = log(lambda_d)/ts
% log() returns the principal branch, so Im(lambda_c) is the smallest-magnitude
% imaginary part (valid as long as there is no aliasing).
lam_c = log(p8)/ts;
wn    = abs(lam_c);                 % undamped natural frequency (rad/s)
zeta  = -real(lam_c)./wn;           % damping ratio
fn    = wn/(2*pi);                  % natural frequency (Hz)
fd    = abs(imag(lam_c))/(2*pi);    % damped frequency (Hz)

[~, ord] = sort(zeta);              % lightly damped eigenvalues first
T51 = table(p8(ord), lam_c(ord), fn(ord), fd(ord), zeta(ord), ...
    'VariableNames', {'lambda_d','lambda_c','fn_Hz','fd_Hz','zeta'});
disp(T51)

% ---- Label the four conjugate pairs ----
up = find(imag(lam_c) > 0);         % one member of each conjugate pair (4 expected)
[~, o] = sort(zeta(up));            % ascending damping
res = up(o(1:2));                   % two lightly damped pairs -> resonators
lp  = up(o(3:4));                   % two more damped pairs   -> low-pass filters
[~, k] = sort(fn(res), 'descend');   res = res(k);   % RES1 = higher frequency
[~, k] = sort(zeta(lp), 'descend');  lp  = lp(k);    % LP1  = more damped
grp      = [res; lp];               % indices into p8: RES1, RES2, LP1, LP2
grp_name = {'RES1','RES2','LP1','LP2'};
for g = 1:4
    fprintf('%s: lambda_c = %.3f %+.3fj, fn = %.3f Hz, zeta = %.4f\n', ...
        grp_name{g}, real(lam_c(grp(g))), imag(lam_c(grp(g))), fn(grp(g)), zeta(grp(g)));
end


% Which subsystems survive (are poles) in each channel? ----
% Modal contribution of each eigenvalue to each channel (ns = 8 model)
[V, Dm] = eig(A8);
W   = inv(V);
lam = diag(Dm);
contrib = zeros(4, 6);  c = 0;
for i = 1:2
    for j = 1:3
        c = c + 1;
        r = (C8(i,:)*V).' .* (W*B8(:,j));     % residue of each mode in channel (i,j)
        s = abs(r) ./ (1 - abs(lam));         % weight by how long the mode rings
        for g = 1:4
            % match group g's eigenvalue to its entry in lam
            [~, kk] = min(abs(lam - p8(grp(g))));
            contrib(g,c) = s(kk);
        end
    end
end
% Normalize each channel so the largest contribution is 1
contrib_n = contrib ./ max(contrib, [], 1);
disp(array2table(contrib_n, 'RowNames', grp_name, 'VariableNames', chan_lbl))
isPole = contrib_n > 0.5;   % modal-contribution threshold (clear gap between 0.1 and 0.87)
disp('Subsystem is a pole of the channel (1) or cancelled (0):')
disp(array2table(double(isPole), 'RowNames', grp_name, 'VariableNames', chan_lbl))

% Define column labels matching the (i=1:2, j=1:3) loop order
chan_lbl = {'H11','H12','H13','H21','H22','H23'};

% Exact DC gains H(w=0) = C(I - A)^(-1)B for series vs. parallel check
H_dc = C8 * ((eye(8) - A8) \ B8);
disp('DC gains (rows = y1, y2; cols = u1, u2, u3):')
disp(array2table(H_dc, 'RowNames', {'y1','y2'}, 'VariableNames', {'u1','u2','u3'}))

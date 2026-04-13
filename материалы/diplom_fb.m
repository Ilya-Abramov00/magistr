%% Вариант А: жёсткое разбиение, центры -1.0, 0, 1.0 МГц
clear; clc;

Fs = 3e6; T = 2.5e-3;
N_total = round(T * Fs); t = (0:N_total-1)/Fs;

% ----- Сигналы -----
f0 = 0.4e6; f1 = 1.4e6;
delta_phi0 = f0/Fs; delta_delta = (f1-f0)/(N_total*Fs);
n = (0:N_total-1).'; phi = n*delta_phi0 + (n.*(n-1)/2)*delta_delta;
s_lfm = exp(1j*2*pi*phi).';

B_sinc = 0.5e6; t_sinc = t - T/2;
s_sinc = sinc(B_sinc * t_sinc);

f_sin = -0.9e6; s_sin = exp(1j*2*pi*f_sin*t);

B_gauss = 0.4e6; sigma_g = 1/B_gauss; alpha = -1/(2*sigma_g^2*Fs^2);
n_shift = (0:N_total-1) - N_total/2; s_gauss_env = exp(alpha * n_shift.^2);
f_gauss = -1.2e6; s_gauss = s_gauss_env .* exp(1j*2*pi*f_gauss*t);

x_clean = 1.0*s_lfm + 2.0*s_sinc + 1.0*s_sin + 1.0*s_gauss;
SNR_dB = 25;
signal_power = mean(abs(x_clean).^2);
noise_power = signal_power / (10^(SNR_dB/10));
noise = sqrt(noise_power/2) * (randn(size(x_clean)) + 1j*randn(size(x_clean)));
x = reshape(x_clean + noise, 1, []);

% ----- Параметры разбиения -----
N_sub = 3;
fc_list = [-1e6, 0, 1e6];                   % центры подканалов
f_edges = [-1.5, -0.5, 0.5, 1.5] * 1e6;     % номинальные границы (1 МГц)
Fs_sub = Fs / N_sub;                         % 1 МГц
M = N_sub;

nyq = Fs/2;
f_cutoff = (Fs_sub/2) / nyq;                 % 0.5 МГц → 0.5/1.5 = 1/3
lpf = fir1(512, f_cutoff, 'low', blackman(513));

N_total_dec = ceil(N_total / M);
sub_signals = zeros(N_sub, N_total_dec);

for k = 1:N_sub
    fc = fc_list(k);
    x_shifted = x .* exp(-1j*2*pi*fc*t);
    x_filt = filter(lpf, 1, x_shifted);
    delay = floor(length(lpf)/2);
    x_filt = x_filt(delay+1:end);
    x_dec = x_filt(1:M:end);
    if length(x_dec) > N_total_dec
        x_dec = x_dec(1:N_total_dec);
    elseif length(x_dec) < N_total_dec
        x_dec = [x_dec, zeros(1, N_total_dec - length(x_dec))];
    end
    sub_signals(k,:) = x_dec;
end

t_full = (0:N_total-1)/Fs;
t_sub_full = (0:N_total_dec-1)/Fs_sub;

% ----- Визуализация -----
figure('Position', [100 100 1400 900]);
tiledlayout(3, 3, 'TileSpacing', 'compact');

nexttile([1,1]); plot(t_full*1e3, real(x), 'b', t_full*1e3, imag(x), 'r--');
xlabel('Время, мс'); ylabel('Амплитуда'); title('Исходный сигнал + шум');
legend('Re','Im'); grid on; xlim([0 T*1e3]);

nexttile([1,2]);
[Pxx, f_pwelch] = pwelch(x, hamming(1024), 512, 1024, Fs, 'centered');
plot(f_pwelch/1e6, 10*log10(abs(Pxx)), 'b', 'LineWidth',1.2); hold on;
for edge = f_edges, xline(edge/1e6, '--k', 'LineWidth',1.2); end
yl = ylim;
text(-1.0, yl(2)-5, 'ПК1', 'HorizontalAlignment','center', 'Color','r','FontSize',9);
text( 0,   yl(2)-5, 'ПК2', 'HorizontalAlignment','center', 'Color','r','FontSize',9);
text( 1.0, yl(2)-5, 'ПК3', 'HorizontalAlignment','center', 'Color','r','FontSize',9);
xlabel('Частота, МГц'); ylabel('Мощность, дБ');
title('Спектр исходного сигнала'); xlim([-Fs/2 Fs/2]/1e6); grid on; hold off;

for k = 1:N_sub
    nexttile;
    plot(t_sub_full*1e3, real(sub_signals(k,:)), 'b', t_sub_full*1e3, imag(sub_signals(k,:)), 'r--');
    xlabel('Время, мс'); ylabel('Амплитуда');
    title(sprintf('ПК%d: [%.2f, %.2f] МГц', k, f_edges(k)/1e6, f_edges(k+1)/1e6));
    legend('Re','Im'); grid on; xlim([0 T*1e3]);
end

for k = 1:N_sub
    nexttile;
    y = sub_signals(k,:); y(isnan(y)|isinf(y)) = 0;
    [Pyy, f_sub] = pwelch(y, hamming(256), 128, 256, Fs_sub, 'centered');
    plot(f_sub/1e6, 10*log10(abs(Pyy)), 'LineWidth',1.2);
    xlabel('Частота, МГц'); ylabel('Мощность, дБ');
    title(sprintf('Спектр ПК%d', k)); xlim([-Fs_sub/2 Fs_sub/2]/1e6); grid on;
end

sgtitle('Вариант А: жёсткое разбиение (центры -1.0, 0, 1.0 МГц)');
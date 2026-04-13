%% Вариант Б: с перекрытием и усиленной фильтрацией (подавление алиасинга)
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
fc_list = [-1e6, 0, 1e6];
f_edges_final = [-1.5, -0.5, 0.5, 1.5] * 1e6;
Fs_sub = Fs / N_sub;   % 1 МГц
M = N_sub;

% Антиалиасинговый ФНЧ (расширенная полоса 0.55 МГц, порядок 1024)
nyq = Fs/2;
f_cutoff = 0.55e6 / nyq;
lpf = fir1(1024, f_cutoff, 'low', blackman(1025));

% Постфильтр (сужение до 1 МГц, частота среза 0.45 МГц для лучшего подавления)
f_cutoff_post = 0.45e6 / (Fs_sub/2);
lpf_post = fir1(256, f_cutoff_post, 'low');

N_total_dec = ceil(N_total / M);
sub_signals = zeros(N_sub, N_total_dec);

for k = 1:N_sub
    fc = fc_list(k);
    x_shifted = x .* exp(-1j*2*pi*fc*t);
    x_filt = filter(lpf, 1, x_shifted);
    delay = floor(length(lpf)/2);
    x_filt = x_filt(delay+1:end);
    x_dec = x_filt(1:M:end);
    x_dec = filter(lpf_post, 1, x_dec);
    delay_post = floor(length(lpf_post)/2);
    x_dec = x_dec(delay_post+1:end);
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
f_edges_wide = [-1.6, -0.5, 0.5, 1.6] * 1e6;
for edge = f_edges_wide, xline(edge/1e6, '--k', 'LineWidth',1.2); end
for edge = f_edges_final, xline(edge/1e6, '-.', 'Color',[0.5 0 0.5], 'LineWidth',1.5); end
yl = ylim;
text(-1.05, yl(2)-3, 'ПК1 (1.1)', 'HorizontalAlignment','center', 'Color','k','FontSize',8);
text( 0,     yl(2)-3, 'ПК2 (1.1)', 'HorizontalAlignment','center', 'Color','k','FontSize',8);
text( 1.05,  yl(2)-3, 'ПК3 (1.1)', 'HorizontalAlignment','center', 'Color','k','FontSize',8);
text(-1.0,  yl(2)-8, 'ПК1 (1.0)', 'HorizontalAlignment','center', 'Color',[0.5 0 0.5],'FontSize',8);
text( 0,    yl(2)-8, 'ПК2 (1.0)', 'HorizontalAlignment','center', 'Color',[0.5 0 0.5],'FontSize',8);
text( 1.0,  yl(2)-8, 'ПК3 (1.0)', 'HorizontalAlignment','center', 'Color',[0.5 0 0.5],'FontSize',8);
xlabel('Частота, МГц'); ylabel('Мощность, дБ');
title('Спектр исходного сигнала'); xlim([-Fs/2 Fs/2]/1e6); grid on; hold off;

for k = 1:N_sub
    nexttile;
    plot(t_sub_full*1e3, real(sub_signals(k,:)), 'b', t_sub_full*1e3, imag(sub_signals(k,:)), 'r--');
    xlabel('Время, мс'); ylabel('Амплитуда');
    title(sprintf('ПК%d: [%.2f, %.2f] МГц', k, f_edges_final(k)/1e6, f_edges_final(k+1)/1e6));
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

sgtitle('Вариант Б: с перекрытием и усиленной фильтрацией');
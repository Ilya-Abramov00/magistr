clear; close all; clc;

%% Параметры
fs = 10e6;          % частота дискретизации, Гц
N = 2e3;            % количество отсчётов
B = 2e6;            % полоса сигнала, Гц
A = 1;              % амплитуда (для всех сигналов, кроме OFDM)
N_plot = N;         % число отсчётов для отображения на временных графиках

% Временная ось
t = (0:N-1)/fs;     % время, с
% Частотная ось для спектра (односторонний)
f = (0:N-1)/N * fs; % Гц

%% 1. ЛЧМ-сигнал
T = N/fs;
mu = B/T;
s_chirp = A * exp(1j*2*pi * (-B/2 * t + mu/2 * t.^2));

figure('Name','ЛЧМ');
subplot(2,1,1);
plot(t(1:N_plot)*1e6, real(s_chirp(1:N_plot)), 'b');
xlabel('Время, мкс');
ylabel('Re(s)');
title('ЛЧМ-сигнал');
grid on;

S_chirp = fftshift(fft(s_chirp));
f_shift = f - fs/2;
subplot(2,1,2);
plot(f_shift/1e6, abs(S_chirp)/max(abs(S_chirp)), 'r');
xlabel('Частота, МГц');
ylabel('Амплитуда (норм.)');
title('Спектр ЛЧМ');
xlim([-fs/2 fs/2]/1e6);
grid on;

%% 2. Sinc-импульс
beta = B/fs;
n = (0:N-1) - N/2;
s_sinc = A * sinc(beta * n);

figure('Name','Sinc-импульс');
subplot(2,1,1);
plot(t(1:N_plot)*1e6, real(s_sinc(1:N_plot)), 'b');
xlabel('Время, мкс');
ylabel('Re(s)');
title('Sinc-импульс');
grid on;

S_sinc = fftshift(fft(s_sinc));
subplot(2,1,2);
plot(f_shift/1e6, abs(S_sinc)/max(abs(S_sinc)), 'r');
xlabel('Частота, МГц');
ylabel('Амплитуда (норм.)');
title('Спектр Sinc-импульса');
xlim([-fs/2 fs/2]/1e6);
grid on;

%% 3. Sinc²-импульс (треугольный спектр)
x = pi * B * n / (2*fs);
s_sinc2 = A * (B/2) * (sin(x+eps)./(x+eps)).^2;
s_sinc2(n==0) = A * B/2;

figure('Name','Sinc^2-импульс');
subplot(2,1,1);
plot(t(1:N_plot)*1e6, real(s_sinc2(1:N_plot)), 'b');
xlabel('Время, мкс');
ylabel('Re(s)');
title('Sinc^2-импульс');
grid on;

S_sinc2 = fftshift(fft(s_sinc2));
subplot(2,1,2);
plot(f_shift/1e6, abs(S_sinc2)/max(abs(S_sinc2)), 'r');
xlabel('Частота, МГц');
ylabel('Амплитуда (норм.)');
title('Спектр Sinc^2-импульса (треугольный)');
xlim([-fs/2 fs/2]/1e6);
grid on;

%% 4. Экспоненциальный импульс (лоренцев)
sigma = 1.22 / B;
p = pi * sigma^2;
q = pi / fs^2;
n_shift = n;
s_exp = A *p ./ (p + q * n_shift.^2);

figure('Name','Экспоненциальный импульс');
subplot(2,1,1);
plot(t(1:N_plot)*1e6, real(s_exp(1:N_plot)), 'b');
xlabel('Время, мкс');
ylabel('Re(s)');
title('Экспоненциальный импульс');
grid on;

S_exp = fftshift(fft(s_exp));
subplot(2,1,2);
plot(f_shift/1e6, abs(S_exp)/max(abs(S_exp)), 'r');
xlabel('Частота, МГц');
ylabel('Амплитуда (норм.)');
title('Спектр экспоненциального импульса');
xlim([-fs/2 fs/2]/1e6);
grid on;

%% 5. Гауссовский импульс
sigma_g = 1 / B;
alpha = -1/(2*sigma_g^2 * fs^2);
s_gauss =  exp(alpha * n_shift.^2);

figure('Name','Гауссовский импульс');
subplot(2,1,1);
plot(t(1:N_plot)*1e6, real(s_gauss(1:N_plot)), 'b');
xlabel('Время, мкс');
ylabel('Re(s)');
title('Гауссовский импульс');
grid on;

S_gauss = fftshift(fft(s_gauss));
subplot(2,1,2);
plot(f_shift/1e6, abs(S_gauss)/max(abs(S_gauss)), 'r');
xlabel('Частота, МГц');
ylabel('Амплитуда (норм.)');
title('Спектр гауссовского импульса');
xlim([-fs/2 fs/2]/1e6);
grid on;

%% 6. OFDM-сигнал с FM4
M = 2^nextpow2(N);
beta = B/fs;
Nnull = round((1 - beta) * M / 2) * 2;
active_start = Nnull/2;
active_end = M - Nnull/2 - 1;

freq_vec = zeros(M,1);
for k = active_start:active_end
    I = 2*randi([0,1])-1;
    Q = 2*randi([0,1])-1;
    freq_vec(k+1) = I + 1j*Q;
end

s_ofdm = ifft(ifftshift(freq_vec)) * sqrt(M);
s_ofdm = s_ofdm(1:N);

figure('Name','OFDM');
subplot(2,1,1);
plot(t(1:N_plot)*1e6, real(s_ofdm(1:N_plot)), 'b');
xlabel('Время, мкс');
ylabel('Re(s)');
title('OFDM-сигнал');
grid on;

S_ofdm = fftshift(fft(s_ofdm));
subplot(2,1,2);
plot(f_shift/1e6, abs(S_ofdm)/max(abs(S_ofdm)), 'r');
xlabel('Частота, МГц');
ylabel('Амплитуда (норм.)');
title('Спектр OFDM');
xlim([-fs/2 fs/2]/1e6);
grid on;

%% 7. ППРЧ (FHSS) сигнал с информационным сигналом sinc
% Параметры ППРЧ
T_step = 66e-6;          % длительность шага, с
N_step = round(T_step * fs);
num_steps = floor(N / N_step); % число полных шагов (должно быть 4)

% Заданная последовательность частот для каждого шага (в Гц)
f_hop_seq = [-3e6, 3e6, 0]; % точно 4 значения

% Проверка соответствия числа шагов и длины последовательности
if num_steps ~= length(f_hop_seq)
    error('Число шагов (%d) не равно длине последовательности частот (%d)', num_steps, length(f_hop_seq));
end

% Генерация сигнала с непрерывной фазой
s_fhss = zeros(N,1);
phase = 0;
beta = B/fs; % относительная полоса для sinc

for step = 0:num_steps-1
    % текущая частота из последовательности
    f_curr = f_hop_seq(step+1);
    % индексы этого шага
    idx_start = step * N_step + 1;
    idx_end = (step+1) * N_step;
    
    % локальное время внутри шага (центрированные индексы)
    n_local = (0:N_step-1) - N_step/2;
    % Информационный сигнал sinc
    s_info = A * sinc(beta * n_local);
    
    % Применяем частотный сдвиг с накоплением фазы
    for i = 1:N_step
        s_fhss(idx_start + i - 1) = s_info(i) * exp(1j*2*pi*phase);
        phase = phase + f_curr/fs; % обновление фазы
    end
end

figure('Name','ППРЧ');
subplot(2,1,1);
plot(t(1:N_plot)*1e6, real(s_fhss(1:N_plot)), 'b');
xlabel('Время, мкс');
ylabel('Re(s)');
title('ППРЧ-сигнал (FHSS) с информационным сигналом sinc');
grid on;

S_fhss = fftshift(fft(s_fhss));
subplot(2,1,2);
plot(f_shift/1e6, abs(S_fhss)/max(abs(S_fhss)), 'r');
xlabel('Частота, МГц');
ylabel('Амплитуда (норм.)');
title('Спектр ППРЧ');
xlim([-fs/2 fs/2]/1e6);
grid on;
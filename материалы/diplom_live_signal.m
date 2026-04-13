%% Иллюстрация обработки двух запросов одинаковой длительности для периодического источника
clear; close all; clc;

% =========================================================================
% Параметры источника (периодический импульсный сигнал)
% =========================================================================
T = 1;              % период повторения, с
Q = 0.5;            % скважность (отношение длительности импульса к периоду)
tau = Q * T;        % длительность импульса, с
fd = 1000;          % частота дискретизации, Гц
f_signal = 20;      % частота заполнения импульсов, Гц

% =========================================================================
% Параметры клиентских запросов (одинаковая длительность)
% =========================================================================
duration = 2;             % длительность каждого запроса, с
N = round(duration * fd);   % число отсчётов в каждом запросе

delay1 = 0;                 % старт первого запроса, с
pause_duration = 1.2;       % пауза между запросами, с
delay2 = delay1 + duration + pause_duration; % старт второго запроса

% =========================================================================
% Генерация опорной периодической последовательности (несколько периодов)
% =========================================================================
n_periods = 6;
t_total = 0:1/fd:(n_periods*T - 1/fd);
sig_total = zeros(size(t_total));
phase_cont = 0;

for k = 1:n_periods
    idx_start = round((k-1)*T*fd) + 1;
    idx_end = round(((k-1)*T + tau)*fd);
    if idx_end > length(t_total), idx_end = length(t_total); end
    t_pulse = t_total(idx_start:idx_end) - (k-1)*T;
    sig_pulse = sin(2*pi*f_signal*t_pulse + phase_cont);
    sig_total(idx_start:idx_end) = sig_pulse;
    phase_cont = phase_cont + 2*pi*f_signal*tau;
end

% =========================================================================
% Функция извлечения фрагмента сигнала по запросу
% =========================================================================
function [sig_out, new_phase] = extract_request(sig_total, t_total, T, fd, delay, duration, phase_in, tau, f_signal)
    N = round(duration * fd);
    sig_out = zeros(1, N);
    for n = 0:N-1
        t_abs = delay + n/fd;
        per = floor(t_abs / T);
        t_in_period = mod(t_abs, T);
        if t_in_period < tau
            idx_total = round(t_in_period * fd) + per * round(T*fd) + 1;
            if idx_total <= length(sig_total)
                sig_out(n+1) = sig_total(idx_total);
            else
                sig_out(n+1) = sin(2*pi*f_signal*t_in_period + phase_in + 2*pi*f_signal*per*T);
            end
        end
    end
    t_end_abs = delay + duration;
    per_end = floor(t_end_abs / T);
    t_in_period_end = mod(t_end_abs, T);
    if t_in_period_end <= tau
        new_phase = phase_in + 2*pi*f_signal*(per_end*T + t_in_period_end);
    else
        new_phase = phase_in + 2*pi*f_signal*(per_end*T + tau);
    end
end

% Извлечение сигналов для запросов
[req1, phase_after1] = extract_request(sig_total, t_total, T, fd, delay1, duration, 0, tau, f_signal);
[req2, ~] = extract_request(sig_total, t_total, T, fd, delay2, duration, phase_after1, tau, f_signal);

% =========================================================================
% Построение графиков с улучшенной визуализацией стартов запросов
% =========================================================================
figure('Position', [100 100 1000 700]);

% --- Верхний график: исходный сигнал + области и метки запросов ---
subplot(3,1,1);
plot(t_total, sig_total, 'b', 'LineWidth', 1.2); hold on;
y_lim = ylim;
x_lim = xlim;

% Полупрозрачные области запросов
fill([delay1 delay1+duration delay1+duration delay1], ...
     [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], 'r', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
fill([delay2 delay2+duration delay2+duration delay2], ...
     [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], 'g', 'FaceAlpha', 0.1, 'EdgeColor', 'none');

% Утолщённые вертикальные линии в моменты старта
xline(delay1, '--r', 'LineWidth', 2.5);
xline(delay2, '--g', 'LineWidth', 2.5);

% Вычисление нормализованных координат для стрелок
ax = gca;
x_norm1 = (delay1 - x_lim(1)) / diff(x_lim) * ax.Position(3) + ax.Position(1);
x_norm2 = (delay2 - x_lim(1)) / diff(x_lim) * ax.Position(3) + ax.Position(1);
y_top = ax.Position(2) + ax.Position(4);   % верхняя граница осей (норм. ед.)

% Стрелки сверху вниз
annotation('arrow', [x_norm1 x_norm1], [y_top+0.05 y_top], 'Color', 'r', 'LineWidth', 1.5, 'HeadWidth', 8, 'HeadLength', 8);
annotation('arrow', [x_norm2 x_norm2], [y_top+0.05 y_top], 'Color', 'g', 'LineWidth', 1.5, 'HeadWidth', 8, 'HeadLength', 8);

% Текстовые метки над стрелками (в координатах данных)
text(ax, delay1, y_lim(2)+0.25*diff(y_lim), 'Старт 1', 'Color','r', ...
    'HorizontalAlignment','center', 'FontSize',11, 'FontWeight','bold');
text(ax, delay2, y_lim(2)+0.25*diff(y_lim), 'Старт 2', 'Color','g', ...
    'HorizontalAlignment','center', 'FontSize',11, 'FontWeight','bold');

% Дополнительная аннотация периода
%text(T/2, 1.15, sprintf('T = %.1f с', T), 'HorizontalAlignment','center', 'FontSize',11);

xlabel('Время, с'); ylabel('Амплитуда');
title('Исходный периодический сигнал источника');
legend('Сигнал', 'Запрос 1', 'Запрос 2', 'Location','northeast');
grid on;

% --- Средний график: первый запрос ---
subplot(3,1,2);
t_req1 = delay1 + (0:N-1)/fd;
plot(t_req1, req1, 'r', 'LineWidth', 1.2);
xlabel('Время, с'); ylabel('Амплитуда');
title(sprintf('Ответ на первый запрос (старт = %.2f с)', delay1));
grid on;

% --- Нижний график: второй запрос ---
subplot(3,1,3);
t_req2 = delay2 + (0:N-1)/fd;
plot(t_req2, req2, 'g', 'LineWidth', 1.2);
xlabel('Время, с'); ylabel('Амплитуда');
title(sprintf('Ответ на второй запрос (старт = %.2f с)', delay2));
grid on;
clear all; close all; clc;

% Приёмные системы
rx1 = [0, 0];
rx2 = [10, 0];

% Источники (координаты и свойства)
% Формат: {Название, X, Y, Тип_видимости, ID}
% Тип видимости: 'common' - общий, 'unique1' - только ПС1, 'unique2' - только ПС2
sources = {
    'ППРЧ',               2.5,   4.0,  'unique1', 1;
    'OFDM',                      6.0,   2.0,  'common',  2;
    'ЛЧМ',               1.5,   4.0,  'common',  3;
    'Экспоненциальный импульс',  8.0,  -5.0,  'common',  4;
    'Импульс с треугольным спектром', 4.5, -2.0, 'common', 5;
    'Файловый (неизв.)',        -1.5,   3.0,  'common',  6;
    'Файловый (аналог ТВ)',     13.0,  -7.0,  'unique2', 7
};

% Цвета
colorRx1 = [0.00 0.45 0.74];  % синий
colorRx2 = [0.85 0.33 0.10];  % оранжевый
colorCommon = [0.47 0.67 0.19]; % зелёный

figure('Position', [100, 100, 1200, 800]);
hold on; grid on; axis equal;
xlabel('Восток (км)', 'FontSize', 12);
ylabel('Север (км)', 'FontSize', 12);
title('Геометрия сцены: расположение приёмных систем и источников радиоизлучения', 'FontSize', 14);

%% 1. Приёмные системы
plot(rx1(1), rx1(2), '^', 'MarkerSize', 14, 'MarkerFaceColor', colorRx1, ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
plot(rx2(1), rx2(2), '^', 'MarkerSize', 14, 'MarkerFaceColor', colorRx2, ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
text(rx1(1)-0.8, rx1(2)-0.5, 'ПС 51433', 'Color', colorRx1, 'FontWeight', 'bold', 'FontSize', 11);
text(rx2(1)-0.8, rx2(2)-0.5, 'ПС 51434', 'Color', colorRx2, 'FontWeight', 'bold', 'FontSize', 11);

%% 2. Функция расчёта азимута (в градусах, от севера по часовой стрелке)
function az = calculate_azimuth(rx, src)
    dx = src(1) - rx(1);
    dy = src(2) - rx(2);
    az_rad = atan2(dx, dy);
    az = mod(rad2deg(az_rad), 360);
end

%% 3. Функция расчёта расстояния (км)
function dist = calculate_distance(rx, src)
    dx = src(1) - rx(1);
    dy = src(2) - rx(2);
    dist = sqrt(dx^2 + dy^2);
end

%% 4. Траектория движения импульса с треугольным спектром (вертикальная линия)
% Движение по вертикали от Y = -4 км до Y = 0 км, X = 4.5 км
y_start = -4.0;
y_end = 0;
x_track = 4.5;
y_traj_line = linspace(y_start, y_end, 100);
x_traj_line = x_track * ones(1, 100);
plot(x_traj_line, y_traj_line, 'k-', 'LineWidth', 1.8);

% Текущее положение импульса с треугольным спектром (в момент съёмки — середина траектории)
x_curr = 4.5;
y_curr = -2.0;
plot(x_curr, y_curr, 'o', 'MarkerSize', 12, 'MarkerFaceColor', colorCommon, ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
text(x_curr+0.5, y_curr+0.2, 'Импульс с треуг. спектром', 'FontSize', 8, 'Color', colorCommon, 'FontWeight', 'bold');

% Стрелки направления движения (вверх и вниз)
quiver(x_track, y_start + 0.3, 0, 0.6, 'k', 'MaxHeadSize', 0.5, 'LineWidth', 1.2, 'AutoScale', 'off');
quiver(x_track, y_end - 0.3, 0, -0.6, 'k', 'MaxHeadSize', 0.5, 'LineWidth', 1.2, 'AutoScale', 'off');

%% 5. Расчёт для крайних точек траектории импульса с треугольным спектром
fprintf('\n========== РАСЧЁТ ДЛЯ ИМПУЛЬСА С ТРЕУГОЛЬНЫМ СПЕКТРОМ (вертикальная траектория) ==========\n\n');

% Нижняя точка (4.5, -4)
src_bottom = [4.5, -4];
az1_bottom = calculate_azimuth(rx1, src_bottom);
dist1_bottom = calculate_distance(rx1, src_bottom);
az2_bottom = calculate_azimuth(rx2, src_bottom);
dist2_bottom = calculate_distance(rx2, src_bottom);

% Верхняя точка (4.5, 0)
src_top = [4.5, 0];
az1_top = calculate_azimuth(rx1, src_top);
dist1_top = calculate_distance(rx1, src_top);
az2_top = calculate_azimuth(rx2, src_top);
dist2_top = calculate_distance(rx2, src_top);

fprintf('Крайние точки траектории (вертикаль X = 4.5 км):\n\n');
fprintf('%-15s %-20s %-20s\n', 'Точка', 'ПС 51433', 'ПС 51434');
fprintf('%-15s %-10s %-10s %-10s %-10s\n', '', 'R (км)', 'Азим.(°)', 'R (км)', 'Азим.(°)');
fprintf('--------------------------------------------------------------------------------\n');
fprintf('%-15s %-10.2f %-10.1f %-10.2f %-10.1f\n', 'Нижняя (-4)', dist1_bottom, az1_bottom, dist2_bottom, az2_bottom);
fprintf('%-15s %-10.2f %-10.1f %-10.2f %-10.1f\n', 'Верхняя (0)', dist1_top, az1_top, dist2_top, az2_top);
fprintf('--------------------------------------------------------------------------------\n');

% Расчёт ослабления
ratio_bottom = dist2_bottom / dist1_bottom;
att_bottom = 20 * log10(ratio_bottom);
ratio_top = dist2_top / dist1_top;
att_top = 20 * log10(ratio_top);

fprintf('\nОтносительное ослабление (ПС34 относительно ПС33):\n');
fprintf('  • Нижняя точка: R2/R1 = %.3f → ослабление = %.2f дБ\n', ratio_bottom, att_bottom);
fprintf('  • Верхняя точка: R2/R1 = %.3f → ослабление = %.2f дБ\n', ratio_top, att_top);

fprintf('\nИзменение мощности при движении от нижней к верхней точке:\n');
delta_P1 = 20 * log10(dist1_bottom / dist1_top);
delta_P2 = 20 * log10(dist2_bottom / dist2_top);
fprintf('  • На ПС 51433: мощность возрастает на +%.2f дБ\n', delta_P1);
fprintf('  • На ПС 51434: мощность возрастает на +%.2f дБ\n', delta_P2);

% Диапазоны изменения азимута
az_range1 = az1_bottom - az1_top;
az_range2 = az2_top - az2_bottom;
fprintf('\nДиапазоны изменения азимута:\n');
fprintf('  • ПС 51433: %.1f° → %.1f° (размах %.1f°)\n', az1_bottom, az1_top, az_range1);
fprintf('  • ПС 51434: %.1f° → %.1f° (размах %.1f°)\n', az2_bottom, az2_top, az_range2);

% Рекомендуемые шаги
fprintf('\n===== РЕКОМЕНДУЕМЫЕ ПАРАМЕТРЫ ДЛЯ JSON =====\n');
fprintf('Для ПС 51433:\n');
fprintf('  "begin": -21, "end": 21, "step": 3  (азимут)\n');
fprintf('  "begin": -1.26, "end": 1.26, "step": 0.2  (мощность)\n\n');
fprintf('Для ПС 51434:\n');
fprintf('  "begin": -18, "end": 18, "step": 3  (азимут)\n');
fprintf('  "begin": -0.92, "end": 0.92, "step": 0.2  (мощность)\n');

%% 6. Сбор данных для таблицы
results = {};

for i = 1:size(sources, 1)
    name = sources{i,1};
    x = sources{i,2};
    y = sources{i,3};
    visType = sources{i,4};
    id = sources{i,5};
    
    src_pos = [x, y];
    
    % Расчёт для ПС 51433
    if strcmp(visType, 'unique2')
        az1 = NaN;
        dist1 = NaN;
        visible1 = false;
    else
        az1 = calculate_azimuth(rx1, src_pos);
        dist1 = calculate_distance(rx1, src_pos);
        visible1 = true;
    end
    
    % Расчёт для ПС 51434
    if strcmp(visType, 'unique1')
        az2 = NaN;
        dist2 = NaN;
        visible2 = false;
    else
        az2 = calculate_azimuth(rx2, src_pos);
        dist2 = calculate_distance(rx2, src_pos);
        visible2 = true;
    end
    
    results{end+1, 1} = name;
    results{end, 2} = id;
    results{end, 3} = sprintf('(%.1f, %.1f)', x, y);
    results{end, 4} = visible1;
    results{end, 5} = dist1;
    results{end, 6} = az1;
    results{end, 7} = visible2;
    results{end, 8} = dist2;
    results{end, 9} = az2;
end

% Специальная обработка для импульса с треугольным спектром (текущее положение)
src_tri = [x_curr, y_curr];
az1_tri = calculate_azimuth(rx1, src_tri);
dist1_tri = calculate_distance(rx1, src_tri);
az2_tri = calculate_azimuth(rx2, src_tri);
dist2_tri = calculate_distance(rx2, src_tri);

results{end+1, 1} = 'Импульс с треуг. спектром (тек. полож.)';
results{end, 2} = 5;
results{end, 3} = sprintf('(%.1f, %.1f)', x_curr, y_curr);
results{end, 4} = true;
results{end, 5} = dist1_tri;
results{end, 6} = az1_tri;
results{end, 7} = true;
results{end, 8} = dist2_tri;
results{end, 9} = az2_tri;

%% 7. Отрисовка общих источников
commonSources = sources(strcmp(sources(:,4), 'common'), :);
for i = 1:size(commonSources, 1)
    name = commonSources{i,1};
    x = commonSources{i,2};
    y = commonSources{i,3};
    id = commonSources{i,5};
    
    if id == 5
        continue;
    end
    
    plot(x, y, 'o', 'MarkerSize', 10, 'MarkerFaceColor', colorCommon, ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1);
    
    offsetX = 0.3;
    offsetY = 0.3;
    if id == 4
        offsetY = -0.5;
    end
    text(x+offsetX, y+offsetY, name, 'FontSize', 9, 'Color', colorCommon, 'FontWeight', 'normal');
end

%% 8. Уникальные источники
% ППРЧ (FHSS) — только для ПС 51433
fhss_x = 2.5; fhss_y = 4.0;
plot(fhss_x, fhss_y, 'o', 'MarkerSize', 10, 'MarkerFaceColor', colorRx1, ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1);
text(fhss_x+0.3, fhss_y+0.3, 'ППРЧ', 'FontSize', 8, 'Color', colorRx1);

% Файловый (аналог ТВ) — только для ПС 51434
tv_x = 13.0; tv_y = -7.0;
plot(tv_x, tv_y, 'o', 'MarkerSize', 10, 'MarkerFaceColor', colorRx2, ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1);
text(tv_x+0.3, tv_y+0.3, 'Файловый (аналог ТВ)', 'FontSize', 8, 'Color', colorRx2);

%% 9. Легенда (в верхнем правом углу)
h_leg1 = plot(nan, nan, '^', 'MarkerSize', 12, 'MarkerFaceColor', colorRx1, 'DisplayName', 'Приёмная система 51433');
h_leg2 = plot(nan, nan, '^', 'MarkerSize', 12, 'MarkerFaceColor', colorRx2, 'DisplayName', 'Приёмная система 51434');
h_leg3 = plot(nan, nan, 'o', 'MarkerSize', 10, 'MarkerFaceColor', colorCommon, 'DisplayName', 'Общий источник');
h_leg4 = plot(nan, nan, 'k-', 'LineWidth', 1.8, 'DisplayName', 'Траектория движения');

% Легенда в правом верхнем углу внутри графика
legend([h_leg1, h_leg2, h_leg3, h_leg4], ...
    'Location', 'northeast', 'FontSize', 10, 'Box', 'on');

%% 10. Оформление
xlim([-3, 16]);
ylim([-9, 7]);
set(gca, 'FontSize', 11);

%% 11. Вывод в командное окно (полная таблица)
fprintf('\n\n========== РАСЧЁТ АЗИМУТОВ И РАССТОЯНИЙ (ВСЕ ИСТОЧНИКИ) ==========\n\n');
fprintf('%-28s %-20s %-20s\n', 'Источник', 'ПС 51433', 'ПС 51434');
fprintf('%-28s %-10s %-10s %-10s %-10s\n', '', 'R (км)', 'Азим.(°)', 'R (км)', 'Азим.(°)');
fprintf('--------------------------------------------------------------------------------\n');

for i = 1:size(results, 1)
    row = results(i, :);
    fprintf('%-28s ', row{1});
    
    if row{4}
        fprintf('%-10.2f %-10.1f ', row{5}, row{6});
    else
        fprintf('%-10s %-10s ', '—', '—');
    end
    
    if row{7}
        fprintf('%-10.2f %-10.1f\n', row{8}, row{9});
    else
        fprintf('%-10s %-10s\n', '—', '—');
    end
end
fprintf('================================================================================\n\n');

%% 12. Расчёт относительного ослабления для всех общих источников
fprintf('\n========== ОТНОСИТЕЛЬНОЕ ОСЛАБЛЕНИЕ СИГНАЛА (ОБЩИЕ ИСТОЧНИКИ) ==========\n\n');
fprintf('%-28s %-10s %-10s %-12s %-12s\n', 'Источник', 'R₁ (км)', 'R₂ (км)', 'R₂/R₁', 'Ослабление (дБ)');
fprintf('--------------------------------------------------------------------------------\n');

for i = 1:size(results, 1)
    row = results(i, :);
    if row{4} && row{7} && ~contains(row{1}, 'треуг')  % общие источники, кроме импульса с треугольным спектром
        R1 = row{5};
        R2 = row{8};
        ratio = R2 / R1;
        attenuation = 20 * log10(ratio);
        fprintf('%-28s %-10.2f %-10.2f %-12.3f %-12.2f\n', row{1}, R1, R2, ratio, attenuation);
    end
end

% Добавляем импульс с треугольным спектром для крайних точек
fprintf('%-28s %-10.2f %-10.2f %-12.3f %-12.2f\n', 'Импульс с треуг. спектром (нижн)', dist1_bottom, dist2_bottom, ratio_bottom, att_bottom);
fprintf('%-28s %-10.2f %-10.2f %-12.3f %-12.2f\n', 'Импульс с треуг. спектром (верхн)', dist1_top, dist2_top, ratio_top, att_top);
fprintf('================================================================================\n\n');

fprintf('Пояснение:\n');
fprintf('  • Положительное ослабление → сигнал на ПС 51433 СИЛЬНЕЕ\n');
fprintf('  • Отрицательное ослабление → сигнал на ПС 51434 СИЛЬНЕЕ\n');
fprintf('  • Ослабление рассчитано по формуле: 20*log10(R2/R1) дБ\n');
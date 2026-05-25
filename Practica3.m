%% Práctica 3: Procesamiento avanzado de señales médicas
% El objetivo de esta actividad es el de aplicar las diferentes herramientas 
% estudiadas en el curso de Procesamiento avanzado de señales médicas.
% ANALISIS DE SEÑAL DESDE BASE DE DATOS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; clear; close all;

%% Primera parte: la base de datos
%% 1. Cargar la señal
% Parámetros extraídos del .hea
ecg = 'x0013';
canales = 19;
fs = 977;
muestras = 228716;
ganancia=2000;

% Leer el archivo binario directamente
fid = fopen([ecg '.dat'], 'r');
datos_raw = fread(fid, [canales, inf], 'bit24')'; 
fclose(fid);

[filas, columnas] = size(datos_raw);
fprintf('El archivo tiene %d canales y %d muestras por canal.\n', columnas, filas);

if filas == muestras
    disp('Coincide con .hea');
else
    fprintf('El .hea es erroneo');
end

% Ahora extraemos la Derivación II 
ecg_II = datos_raw(:, 2) / ganancia; % Aplicamos la ganancia
t = (0:length(ecg_II)-1) / fs;

figure('Name', 'Señal ECG');
plot(t, ecg_II);
xlabel('Tiempo (s)'); ylabel('Amplitud(mV)'); title('Señal ECG');

figure('Name', 'Señal ECG ampliada');
plot(t, ecg_II);
xlabel('Tiempo (s)'); ylabel('Amplitud(mV)'); title('Señal ECG ampliada'); xlim([10 13]);


figure('Name', 'Analisis de ruidos');

% ZOOM PARA DERIVA DE LÍNEA DE BASE 
subplot(3,1,1);
plot(t, ecg_II, 'b');
xlim([3.0, 5.0]); 
title('Deriva de Línea de Base ');
xlabel('Tiempo (s)'); ylabel('Amplitud (mV)');
grid on;
hold on; 
plot([3 5], [0 0], 'r--', 'LineWidth', 1); % Dibujamos una línea roja para notar la curvatura de la base

% ZOOM PARA RUIDO DE LÍNEA (50/60 Hz)
subplot(3,1,2);
plot(t, ecg_II, 'b');
ylim([-0.2, 0.1]); 
title('Interferencia de Red Eléctrica (50/60 Hz)');
xlabel('Tiempo (s)'); ylabel('Amplitud (mV)');
xlim([4.13, 4.18]); 
grid on; grid minor;

% ZOOM PARA RUIDO EMG / ALTA FRECUENCIA 
subplot(3,1,3);
plot(t, ecg_II, 'b');
xlim([3.05, 3.25]); 
title('Ruido Electromiográfico (EMG) y Alta Frecuencia');
xlabel('Tiempo (s)'); ylabel('Amplitud (mV)');
grid on;




%% Segunda parte: filtros

% Deriva de Línea de Base (Paso-Alto IIR)
fc_low = 0.5; 
[b, a] = butter(1, fc_low / (fs/2), 'high');

ecg_linebase = filtfilt(b, a, ecg_II);

figure('Name', 'Filtro paso-alto IIR');
plot(t, ecg_II, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Original'); hold on;
plot(t, ecg_linebase, 'b', 'DisplayName', 'Filtrada');
plot([10 13], [0 0], 'r--', 'LineWidth', 1); 
title('Corrección Línea de Base(IIR paso-alto)');
xlim([10 13]);xlabel('Tiempo (s)'); ylabel('Amplitud(mV)');
legend; grid on;



% Diseño de filtro FIR (Pasa-Bajos)
fc_emg = 35; 
n_order = 100; % Orden del filtro FIR
b_fir = fir1(n_order, fc_emg / (fs/2), 'low');

ecg_fir = filtfilt(b_fir, 1, ecg_II);

figure('Name', 'Filtro paso-bajo FIR');
plot(t, ecg_II, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Original'); hold on;
plot(t, ecg_fir, 'b', 'LineWidth', 1.5, 'DisplayName', 'Filtrado ');
title('Eliminación de Ruido de Alta Frecuencia (FIR paso-bajo');
xlim([3.05, 3.25]);xlabel('Tiempo (s)'); ylabel('Amplitud(mV)');
legend; grid on;
 
%% Filtro IIR: Filtro Chebyshev Tipo I
rp = 0.2; % Ondulación en la banda de paso
ordenCh_iir=3;
fcb2 = 20;
display('Generando filtro Chebyshev Tipo I');
[bCh_iir1, aCh_iir1] = cheby1(ordenCh_iir, rp , fcb2/(fs/2), 'low');
ecg_cheby1 = filtfilt(bCh_iir1, aCh_iir1, ecg_II);

figure('Name', 'Filtro Chebyshev Tipo I');
plot(t, ecg_II, 'r', 'DisplayName', 'Original'); hold on;
plot(t, ecg_cheby1, 'b', 'LineWidth', 1.5, 'DisplayName', 'Filtrado ');
title('Filtrado Chebyshev Tipo I');
xlim([3.05, 3.25]); xlabel('Tiempo (s)'); ylabel('Amplitud(mV)');
legend; grid on; grid minor;

% Filtro notch
f_notch = 50; 
wo = f_notch / (fs/2);  
bw = wo / 35; % Factor de calidad, cuanto más alto, más estrecho el filtro

[b_n, a_n] = iirnotch(wo, bw);
ecg_no_50hz = filtfilt(b_n, a_n, ecg_II);

figure('Name', 'Filtro Notch');
plot(t, ecg_II, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Original'); hold on;
plot(t, ecg_no_50hz, 'b', 'LineWidth', 1.5, 'DisplayName', 'Filtrado ');
title('Eliminación Interferencia de la red');
xlim([3.05, 3.25]); xlabel('Tiempo (s)'); ylabel('Amplitud(mV)');
legend; grid on;



% --- FILTRADO ADAPTATIVO CORREGIDO ---
f_red = 50;            
referencia = sin(2*pi*f_red*t); 

% AJUSTE 1: Bajamos mu para mayor estabilidad (evita que la señal "salte")
mu = 0.01;                   
orden_lms = 32;  
n = length(ecg_II);
w = zeros(orden_lms, 1);    
ecg_filtrado_lms = zeros(1, n);

for i = orden_lms: n
    x = referencia(i:-1:i-orden_lms+1)';
    y = w' * x; % Esto estima el ruido
    
    % AJUSTE 2: El error 'e' es la señal limpia. 
    e = ecg_II(i) - y;
    
    w = w + 2 * mu * e * x;
    ecg_filtrado_lms(i) = e;
end

% AJUSTE 3: Eliminamos el transitorio inicial
% El filtro tarda unas muestras en aprender. Ignoramos el primer segundo.
t_ver = t(t > 3.5); 
original_ver = ecg_II(t > 3.5);
filtrado_ver = ecg_filtrado_lms(t > 3.5);
figure('Name', 'Filtrado Adaptativo LMS');

plot(t, ecg_II, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Original'); hold on;
plot(t, ecg_filtrado_lms, 'b', 'DisplayName', 'Filtrado');
xlim([4.1, 4.3]); 
title('Filtrado LMS');xlabel('Tiempo (s)'); ylabel('Amplitud(mV)');
grid on;



%% filtros en cascada
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ecg_fir_final = filtfilt(b_fir, 1, ecg_linebase);
ecg_no_50hz_final = filtfilt(b_n, a_n, ecg_fir_final);
figure('Name', 'Filtrado Final');
subplot(2,1,1);
plot(t, ecg_II, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Original'); hold on;
plot(t, ecg_no_50hz_final, 'b', 'DisplayName', 'Filtrado');
xlim([0, 5]); 
title('Filtrado Final');xlabel('Tiempo (s)'); ylabel('Amplitud(mV)');

subplot(2,1,2);
plot(t, ecg_II, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Original'); hold on;
plot(t, ecg_no_50hz_final, 'b', 'DisplayName', 'Filtrado');
xlim([4.1, 4.3]); 
title('Filtrado Final Zoom');xlabel('Tiempo (s)'); ylabel('Amplitud(mV)');
grid on;
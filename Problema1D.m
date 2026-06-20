%% TP-1: Problema 1D — Volúmenes Finitos
%
%  Ecuación gobernante: K*A * d²T/dx² + Q*A - h*P*(T - Tamb) = 0
%
%  Condiciones de borde:
%    Izquierda: T(0) = T0   [Dirichlet]
%    Derecha:   dT/dx = 0   [Neumann — aislada]

clear; clc; close all;

%% Parámetros del problema
L    = 1;       % [m]         Longitud del dominio
A    = 0.1;     % [m²]        Área de sección transversal circular
k    = 1;       % [W/(m·K)]   Conductividad térmica
Q    = 25;      % [W/m³]      Generación de calor volumétrica
T0   = 0;       % [°C]        Temperatura en el extremo izquierdo (Dirichlet)
Tamb = 25;      % [°C]        Temperatura del ambiente
h    = 7;       % [W/(m²·K)]  Coeficiente de convección con el ambiente

%% Discretización
N  = 50;           % Número de volúmenes de control (modificar para refinado)
dx = L / N;        % [m]  Tamaño de cada volumen de control
x = ((1:N) - 0.5) * dx;   % [m]  Vector de posiciones nodales (Centros de los VC)

r = sqrt(A / pi);          % [m]  Radio de la sección
P = 2 * pi * r;            % [m]  Perímetro de la sección

%% Armado de matrices
A_mat = zeros(N, N);  % Matriz de coeficientes
b_vec = zeros(N, 1);  % Vector de términos independientes

for i = 1:N
    if i == 1    % ── Nodo izquierdo: condición de T0
        A_mat(1,1) = -A * 3 * k / dx - h * P * dx;
        A_mat(1,2) = A * k / dx;
        b_vec(1) = -h * P * dx * Tamb - 2 * k * T0 * A / dx - Q * A * dx;

    elseif i == N   % ── Nodo derecho: condición aislada
        A_mat(N, N-1) = k * A / dx;                     % nodo n-1
        A_mat(N, N) = -k * A / dx - h * P * dx;        % Convección hacia el ambiente
        b_vec(N) = -h * P * dx * Tamb - Q * A * dx; % Fuente considerando la convección

    else   % ── Nodos interiores
        A_mat(i,i) = (-2 * k * A / dx - h * P * dx);   % nodo i
        A_mat(i,i+1) = k * A / dx;                      % nodo i+1
        A_mat(i,i-1) = k * A / dx;                      % nodo i-1
        b_vec(i) = -h * P * dx * Tamb - Q * A * dx; % 2 veces convección
    end
end

%% Resolución del sistema de ecuaciones
T_num = A_mat \ b_vec;   % [°C]  Solución numérica (temperatura en cada nodo)

%% Solución teórica con dsolve
syms T(xs)

ode = diff(T, xs, 2) == -Q/k + (2*h/(r*k))*(T-Tamb); % Ecuación diferencial
CC = [T(0)==T0, subs(diff(T,xs), xs, L)==0];         % Condiciones de contorno

Tsol = dsolve(ode,CC);  % Solución analítica

% Valores numéricos para graficar
x_teo = linspace(0, L, 500);
T_teo = double(subs(Tsol, xs, x_teo));

%% Gráfica de resultados
figure(1);
hold on;
plot(x, T_num, 'LineWidth', 2);             % Solución numérica
plot(x_teo, T_teo, 'r--', 'LineWidth', 2);  % Solución teórica
xlabel('Posición x (m)');
ylabel('Temperatura (°C)');
title('Campo de Temperatura en la Barra');
legend('Numérica (FVM)', 'Teórica', 'Location', 'Best');
grid on;
hold off;

%% Cálculo y gráfico del flujo de calor
flujo = (k / dx) * [2 * (T_num(1) - T0); diff(T_num); 0]; % Último flujo es 0 porque está aislado
x_q = 0:dx:L; % Posición de cada volumen

figure(2);
plot(x_q, flujo, 'LineWidth', 2);
xlabel('Posición x (m)');
ylabel('Flujo de Calor (W/m^2)');
title('Flujo de Calor en la Barra');
grid on;

%% Calculo del error
centros = linspace(dx / 2, L - dx / 2, N)';      % Centros de las celdas
T_teo_centros = double(subs(Tsol, xs, centros)); % Evaluar la solución teórica en los centros
error_RMSE = sqrt(mean((T_num - T_teo_centros).^2)) / mean(T_teo_centros) * 100;

fprintf('El error RMSE entre la solución numérica y teórica es: %.4f%%\n', error_RMSE);

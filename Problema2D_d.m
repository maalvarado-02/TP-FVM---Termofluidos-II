%% TP-2 (d) - Flujo de calor en los extremos del dominio
% -------------------------------------------------------------------
% Se resuelve el problema de TP-2 (conduccion 2D estacionaria, placa
% con flujo q0 impuesto en parte de y=0 y T=0 en los otros tres
% bordes) por Volumenes Finitos, para distintas cantidades de
% elementos. En cada caso se calcula el flujo de calor que SALE del
% dominio por cada uno de los tres bordes con T=0 (x=0, x=a, y=b), se
% suman, y se compara contra el flujo que ENTRA por el borde con q0
% (que es un dato conocido: Q_in = q0*a1, fijo, no depende de la
% malla). Esto permite verificar si se conserva la energia al
% refinar la malla.
%
% Mismo estilo simple usado en las partes b) y c): loops explicitos,
% matriz llena (no dispersa), sin funciones.
% -------------------------------------------------------------------

clear; clc; close all;

%% Datos del problema --------------------------------------------------
a  = 1;     % [m] longitud del dominio en x
b  = 1;     % [m] longitud del dominio en y
a1 = 0.6;   % [m] tramo de y=0 donde entra el flujo q0 (0<=x<=a1)
k  = 1;     % [W/(m.K)] conductividad termica
q0 = 30;    % [W/m^2] flujo de calor impuesto en y=0, para 0<=x<=a1

Q_in = q0*a1;   % [W/m] flujo TOTAL que entra al dominio (dato conocido,
                % no depende de la malla: es directamente el area de
                % la franja con flujo impuesto multiplicada por q0)

%% Distintas cantidades de elementos a probar -----------------------------
mallas = [5 10 15 20 25 30 40 50 60 70 80 100 120];

Q_izq   = zeros(1, length(mallas));   % flujo que sale por x=0
Q_der   = zeros(1, length(mallas));   % flujo que sale por x=a
Q_arr   = zeros(1, length(mallas));   % flujo que sale por y=b
Q_out   = zeros(1, length(mallas));   % suma de los tres anteriores
cant_elementos = zeros(1, length(mallas));

for m_idx = 1:length(mallas)

    Nx = mallas(m_idx);
    Ny = mallas(m_idx);
    dx = a/Nx;
    dy = b/Ny;

    n_flujo = round(a1/dx);

    %% --- Armado del sistema A*T=B (igual que en las partes anteriores) ---
    N = Nx*Ny;
    A = zeros(N,N);
    B = zeros(N,1);

    for j = 1:Ny
        for i = 1:Nx

            P  = (j-1)*Nx + i;
            aP = 0;

            % --- vecino OESTE ---
            if i > 1
                W  = (j-1)*Nx + (i-1);
                aW = k*dy/dx;
                A(P,W) = -aW;
            else
                aW = 2*k*dy/dx;      % borde x=0, T=0
            end
            aP = aP + aW;

            % --- vecino ESTE ---
            if i < Nx
                E  = (j-1)*Nx + (i+1);
                aE = k*dy/dx;
                A(P,E) = -aE;
            else
                aE = 2*k*dy/dx;      % borde x=a, T=0
            end
            aP = aP + aE;

            % --- vecino NORTE ---
            if j < Ny
                Nvec = j*Nx + i;
                aN = k*dx/dy;
                A(P,Nvec) = -aN;
            else
                aN = 2*k*dx/dy;      % borde y=b, T=0
            end
            aP = aP + aN;

            % --- vecino SUR (depende de x) ---
            if j > 1
                S  = (j-2)*Nx + i;
                aS = k*dx/dy;
                A(P,S) = -aS;
                aP = aP + aS;
            else
                if i <= n_flujo
                    B(P) = q0*dx;
                end
            end

            A(P,P) = aP;
        end
    end

    T = A\B;
    T = reshape(T, Nx, Ny);

    %% --- Calculo del flujo de calor en cada borde con T=0 -----------------
    % El flujo que sale de la celda de borde hacia la pared (T=0) usa
    % la MISMA formula de conductancia que se uso al armar la matriz:
    % q = (2*k*L_cara/dist) * (T_celda - T_pared), con T_pared=0.
    % Se suma sobre todas las celdas que tocan ese borde para obtener
    % el flujo TOTAL [W/m] que sale por esa cara del dominio.

    q_izq = 0;
    for j = 1:Ny
        q_izq = q_izq + (2*k*dy/dx)*(T(1,j) - 0);
    end

    q_der = 0;
    for j = 1:Ny
        q_der = q_der + (2*k*dy/dx)*(T(Nx,j) - 0);
    end

    q_arr = 0;
    for i = 1:Nx
        q_arr = q_arr + (2*k*dx/dy)*(T(i,Ny) - 0);
    end

    Q_izq(m_idx) = q_izq;
    Q_der(m_idx) = q_der;
    Q_arr(m_idx) = q_arr;
    Q_out(m_idx) = q_izq + q_der + q_arr;

    cant_elementos(m_idx) = Nx*Ny;

    fprintf('Elementos=%5d | Q_izq=%.4f | Q_der=%.4f | Q_arr=%.4f | Q_out=%.4f | Q_in=%.4f | dif=%.2e\n', ...
            cant_elementos(m_idx), q_izq, q_der, q_arr, Q_out(m_idx), Q_in, Q_in-Q_out(m_idx));
end

%% Graficos ----------------------------------------------------------------

% --- Grafico 1: flujo en cada borde, y el total, vs cantidad de elementos
figure;
semilogx(cant_elementos, Q_izq, '-o', 'LineWidth', 1.5); hold on;
semilogx(cant_elementos, Q_der, '-s', 'LineWidth', 1.5);
semilogx(cant_elementos, Q_arr, '-^', 'LineWidth', 1.5);
semilogx(cant_elementos, Q_out, '-k', 'LineWidth', 2);
plot([cant_elementos(1) cant_elementos(end)], [Q_in Q_in], '--r', 'LineWidth', 1.5);
grid on;
xlabel('Cantidad de elementos (Nx \times Ny)');
ylabel('Flujo de calor [W/m]');
legend('Q borde x=0', 'Q borde x=a', 'Q borde y=b', 'Q total (suma)', ...
       'Q entrante (q_0 a_1 = 18 W/m)', 'Location', 'best');
title('Flujo de calor en los bordes vs. cantidad de elementos');

% --- Grafico 2: diferencia entre lo que entra y lo que sale (conservacion)
figure;
semilogx(cant_elementos, Q_in - Q_out, '-o', 'LineWidth', 1.5);
grid on;
xlabel('Cantidad de elementos (Nx \times Ny)');
ylabel('Q_{in} - Q_{out}  [W/m]');
title('Balance de energia: diferencia entre flujo entrante y saliente');
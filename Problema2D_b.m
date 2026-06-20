%% TP-2 (b) - Error RMS de la solucion FVM respecto a la solucion analitica
% -------------------------------------------------------------------
% Para distintas cantidades de elementos, se resuelve la conduccion 2D
% estacionaria por Volumenes Finitos y se compara con la solucion
% ANALITICA dada en el enunciado (serie de Fourier). Se calcula el
% error cuadratico medio (RMS) y se grafica en funcion de la cantidad
% de elementos.
%
% Version simplificada (loops explicitos, sin funciones ni matrices
% dispersas), pensada para que sea facil de leer y explicar, aunque
% no sea la forma mas eficiente de programarlo.
% -------------------------------------------------------------------

clear; clc; close all;

%% Datos del problema --------------------------------------------------
a  = 1;     % [m] longitud del dominio en x
b  = 1;     % [m] longitud del dominio en y
a1 = 0.6;   % [m] tramo de y=0 donde entra el flujo q0 (0<=x<=a1)
k  = 1;     % [W/(m.K)] conductividad termica
q0 = 30;    % [W/m^2] flujo de calor impuesto en y=0, para 0<=x<=a1

M  = 500;    % terminos de la serie en m (cuantos mas, mas exacta la
Nn = 500;    % solucion "teorica"; con 80 ya sobra de precision)

% Distintas cantidades de elementos para ver la convergencia.
% Multiplos de 5 para que a1=0.6 caiga justo en una cara de celda.
mallas = [5 10 15 20 25 30 35 40 45 50 55 60 80 100 140 160];

error_RMS      = zeros(1, length(mallas));
cant_elementos = zeros(1, length(mallas));

%% Recorro cada malla -----------------------------------------------------
for m_idx = 1:length(mallas)

    Nx = mallas(m_idx);
    Ny = mallas(m_idx);
    dx = a/Nx;
    dy = b/Ny;

    xc = ((1:Nx) - 0.5)*dx;   % centros de celda en x
    yc = ((1:Ny) - 0.5)*dy;   % centros de celda en y

    n_flujo = round(a1/dx);   % cantidad de celdas que reciben q0

    %% --- Paso 1: armar el sistema A*T = B (Volumenes Finitos) ----------
    N = Nx*Ny;        % cantidad de incognitas (una por celda)
    A = zeros(N,N);   % matriz del sistema (llena, para que sea simple)
    B = zeros(N,1);   % terminos conocidos (fuentes/flujos)

    for j = 1:Ny
        for i = 1:Nx

            P  = (j-1)*Nx + i;   % numero de incognita de la celda (i,j)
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
                    B(P) = q0*dx;    % zona con flujo q0 impuesto
                end
                % zona aislada: flujo nulo, no se suma nada
            end

            A(P,P) = aP;
        end
    end

    T = A\B;                  % resuelvo el sistema lineal
    T = reshape(T, Nx, Ny);   % paso de vector a matriz T(i,j)

    %% --- Paso 2: solucion analitica (ecuacion del enunciado) -----------
    % T(x,y) = (4*q0*a^2)/(pi*k*b) * suma_m suma_n
    %          [1-cos(m*pi*a1/a)] / (m*(m^2*pi^2 + (a/b)^2*beta_n^2))
    %          * sin(m*pi*x/a) * cos(beta_n*y/b) ,   beta_n = pi*(n-0.5)
    %
    % Se suma termino a termino (m,n). Cada termino es una matriz
    % Nx x Ny que se obtiene multiplicando un vector columna
    % sin(m*pi*xc/a) por un vector fila cos(beta_n*yc/b): el resultado
    % es, en la posicion (i,j), exactamente sin(..xc(i)..)*cos(..yc(j)..),
    % que es lo que pide la formula, evaluado en todos los puntos de la
    % malla a la vez (sin tener que recorrer i,j con otro loop mas).

    T_analitica = zeros(Nx, Ny);

    for mm = 1:M
        for nn = 1:Nn
            beta_n      = pi*(nn - 0.5);
            numerador   = 1 - cos(mm*pi*a1/a);
            denominador = mm*(mm^2*pi^2 + (a/b)^2*beta_n^2);
            coef        = (4*q0*a^2/(pi*k*b)) * numerador/denominador;

            columna_x = sin(mm*pi*xc/a)';     % vector columna (Nx x 1)
            fila_y    = cos(beta_n*yc/b);      % vector fila    (1 x Ny)

            T_analitica = T_analitica + coef*(columna_x*fila_y);
        end
    end

    %% --- Paso 3: error cuadratico medio (RMS) --------------------------
    diferencia = T - T_analitica;
    error_RMS(m_idx)      = sqrt(mean(diferencia(:).^2));
    cant_elementos(m_idx) = Nx*Ny;

    fprintf('Elementos = %5d   ->   error RMS = %.5f °C\n', ...
            cant_elementos(m_idx), error_RMS(m_idx));
end

%% Grafico 1: error RMS vs cantidad de elementos --------------------------
% Este es el grafico que pide el enunciado en la parte b).
figure;
loglog(cant_elementos, error_RMS, '-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
grid on;
xlabel('Cantidad de elementos (Nx \times Ny)');
ylabel('Error RMS [°C]');
title('Error RMS vs. cantidad de elementos');

%% Graficos 2 y 3: comparacion visual FVM vs. solucion teorica (50 elem.) -
% Estos 2 graficos muestran, para la malla de 50x50=2500 elementos (la
% mas fina de la lista, la ultima que se calculo en el loop), el campo
% de temperatura completo: a la izquierda (grafico 2) la solucion de
% FVM, y a la derecha (grafico 3) la solucion teorica (ecuacion del
% enunciado), evaluada en los mismos puntos. Como T, T_analitica, xc,
% yc no se borran al salir del loop, todavia tienen los valores de la
% ultima malla calculada (Nx=Ny=50).
%
% La idea es poder comparar ambos graficos a simple vista: si se ven
% practicamente iguales (misma forma, mismos valores maximos y
% minimos), es la confirmacion visual de que el error es chico -lo
% mismo que ya muestra, en numeros, el grafico 1 de error RMS.

% --- Grafico 2: solucion de Volumenes Finitos (50x50 elementos) ---
figure;
contourf(xc, yc, T', 20, 'LineColor', 'none');
colorbar;
xlabel('x [m]'); ylabel('y [m]');
title('Solucion FVM (50 \times 50 elementos) - T(x,y) [°C]');
axis equal tight;

% --- Grafico 3: solucion teorica/analitica (ecuacion del enunciado) ---
figure;
contourf(xc, yc, T_analitica', 20, 'LineColor', 'none');
colorbar;
xlabel('x [m]'); ylabel('y [m]');
title('Solucion teorica (ecuacion del enunciado) - T(x,y) [°C]');
axis equal tight;
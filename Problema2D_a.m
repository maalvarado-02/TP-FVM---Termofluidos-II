%% TP-2 (a) - Conduccion 2D estacionaria por Volumenes Finitos
% -------------------------------------------------------------------
% Placa rectangular de lados a (en x) y b (en y), SIN generacion de
% calor interna (ecuacion de Laplace: d2T/dx2 + d2T/dy2 = 0).
%
% Condiciones de borde:
%   x = 0          -> T = 0                 (Dirichlet)
%   x = a          -> T = 0                 (Dirichlet)
%   y = b          -> T = 0                 (Dirichlet)
%   y = 0:
%       0  <= x <= a1   -> flujo de calor ENTRANTE q0   (Neumann no homog.)
%       a1 <= x <= a    -> aislado, flujo nulo          (Neumann homog.)
%
% Metodo: Volumenes Finitos, malla "cell-centered" uniforme en x e y.
% Se asume profundidad unitaria en z (problema 2D por unidad de longitud).
% -------------------------------------------------------------------

clear; clc; close all;

%% 1) Datos del problema ---------------------------------------------
a   = 1;      % [m]        longitud del dominio en x
b   = 1;      % [m]        longitud del dominio en y
a1  = 0.6;    % [m]        extension de la zona con flujo impuesto (0<=x<=a1)
k   = 1;      % [W/(m.K)]  conductividad termica (tomada del TP-1)
q0  = 30;     % [W/m^2]    flujo de calor entrante en la franja 0<=x<=a1, y=0
              % NOTA: el enunciado da q0 = 30 W/(m^2.K), pero un flujo de
              % calor no debe llevar "K" (esa unidad es de un coeficiente
              % convectivo h). Se interpreta como q0 = 30 W/m^2, que es
              % consistente con la solucion analitica dada (no depende de h).

%% 2) Discretizacion del dominio (malla cell-centered) ----------------
Nx = 50;      % cantidad de volumenes en direccion x
Ny = 50;      % cantidad de volumenes en direccion y
              % Nx se eligio multiplo de 5 para que una CARA de celda
              % coincida exactamente con x = a1 = 0.6*a (si no, la celda
              % que contiene a1 quedaria mitad con flujo y mitad aislada,
              % lo que complica la condicion de borde).

dx = a/Nx;    % [m] tamaño de celda en x
dy = b/Ny;    % [m] tamaño de celda en y

xc = ((1:Nx) - 0.5)*dx;   % coordenadas x de los centros de celda (1 x Nx)
yc = ((1:Ny) - 0.5)*dy;   % coordenadas y de los centros de celda (1 x Ny)

% Verificacion de que a1 cae justo sobre una cara de celda
if abs(round(a1/dx)*dx - a1) > 1e-9
    warning('a1 no coincide exactamente con una cara de celda. Ajuste Nx.');
end
n_flujo = round(a1/dx);   % cantidad de celdas en x que reciben el flujo q0

%% 3) Ensamble del sistema lineal A*T = B ------------------------------
% Para cada celda P=(i,j) se hace el balance de energia: suma de los
% flujos de calor que entran por sus 4 caras = 0 (estacionario, sin
% generacion). Se escribe en la forma estandar:
%     aP*TP = aW*TW + aE*TE + aN*TN + aS*TS + B_P

idx = @(i,j) (j-1)*Nx + i;   % indice lineal de la celda (i,j)
N = Nx*Ny;
A = sparse(N,N);
B = zeros(N,1);

for j = 1:Ny
    for i = 1:Nx
        P  = idx(i,j);
        aP = 0;

        % ---- Cara OESTE -------------------------------------------
        if i > 1
            aW = k*dy/dx;
            A(P, idx(i-1,j)) = -aW;
        else
            aW = 2*k*dy/dx;      % Dirichlet T=0 en x=0 (distancia dx/2 al borde)
        end
        aP = aP + aW;

        % ---- Cara ESTE --------------------------------------------
        if i < Nx
            aE = k*dy/dx;
            A(P, idx(i+1,j)) = -aE;
        else
            aE = 2*k*dy/dx;      % Dirichlet T=0 en x=a
        end
        aP = aP + aE;

        % ---- Cara NORTE -------------------------------------------
        if j < Ny
            aN = k*dx/dy;
            A(P, idx(i,j+1)) = -aN;
        else
            aN = 2*k*dx/dy;      % Dirichlet T=0 en y=b
        end
        aP = aP + aN;

        % ---- Cara SUR (depende de x: flujo impuesto o aislada) -----
        if j > 1
            aS = k*dx/dy;
            A(P, idx(i,j-1)) = -aS;
            aP = aP + aS;
        else
            % Borde inferior (y=0): el tipo de condicion depende de x
            if i <= n_flujo
                % Zona con flujo de calor IMPUESTO q0 (entra al dominio)
                B(P) = B(P) + q0*dx;   % fuente conocida (no es conductancia)
            end
            % Zona aislada (i > n_flujo): flujo nulo -> no se agrega nada
            % En ambos casos aS = 0 (no es una condicion de temperatura)
        end

        A(P,P) = aP;
    end
end

%% 4) Resolucion del sistema lineal ------------------------------------
Tvec = A\B;                  % vector solucion (N x 1)
T = reshape(Tvec, Nx, Ny);   % T(i,j): fila = posicion en x, columna = posicion en y

fprintf('Temperatura maxima: %.3f C (cerca de la zona de flujo q0)\n', max(Tvec));
fprintf('Temperatura minima: %.3f C\n', min(Tvec));

%% 5) Graficos ----------------------------------------------------------
figure;
contourf(xc, yc, T', 20, 'LineColor', 'none');
colorbar;
xlabel('x [m]'); ylabel('y [m]');
title('Campo de temperatura T(x,y) - FVM 2D [°C]');
axis equal tight;

figure;
surf(xc, yc, T', 'EdgeColor', 'none');
xlabel('x [m]'); ylabel('y [m]'); zlabel('T [°C]');
title('Campo de temperatura T(x,y) - FVM 2D (superficie)');
colorbar; view(45,30);
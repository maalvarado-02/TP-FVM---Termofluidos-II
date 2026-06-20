%% TP-2 (c) - Isotermas del campo de temperatura
% -------------------------------------------------------------------
% Se resuelve el mismo problema de TP-2 (conduccion 2D estacionaria,
% placa con flujo q0 impuesto en una porcion del borde y=0 y el resto
% aislado, y T=0 en los otros tres bordes) por Volumenes Finitos, y se
% grafican las ISOTERMAS (curvas de igual temperatura) para analizar
% la direccion del flujo de calor dentro de la placa.
%
% Mismo estilo simple que en la parte b): todo en un solo bloque, con
% loops explicitos y matriz llena (no dispersa), para que sea facil
% de leer y explicar.
% -------------------------------------------------------------------

clear; clc; close all;

%% Datos del problema --------------------------------------------------
a  = 1;     % [m] longitud del dominio en x
b  = 1;     % [m] longitud del dominio en y
a1 = 0.6;   % [m] tramo de y=0 donde entra el flujo q0 (0<=x<=a1)
k  = 1;     % [W/(m.K)] conductividad termica
q0 = 30;    % [W/m^2] flujo de calor impuesto en y=0, para 0<=x<=a1

%% Malla -----------------------------------------------------------------
Nx = 50;    % cantidad de celdas en x
Ny = 50;    % cantidad de celdas en y
            % multiplo de 5 para que a1=0.6 caiga justo en una cara de celda
dx = a/Nx;
dy = b/Ny;

xc = ((1:Nx) - 0.5)*dx;   % centros de celda en x
yc = ((1:Ny) - 0.5)*dy;   % centros de celda en y

n_flujo = round(a1/dx);   % cantidad de celdas que reciben q0

%% Armado del sistema A*T = B (Volumenes Finitos) ------------------------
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
                B(P) = q0*dx;    % zona con flujo q0 impuesto
            end
            % zona aislada: flujo nulo, no se suma nada
        end

        A(P,P) = aP;
    end
end

T = A\B;
T = reshape(T, Nx, Ny);   % T(i,j)

fprintf('Temperatura maxima: %.3f C\n', max(T(:)));
fprintf('Temperatura minima: %.3f C\n', min(T(:)));

%% Grafico de isotermas ---------------------------------------------------
niveles = 15;   % cantidad de isotermas a dibujar, probamos con 20 pero el se amontonaban mucho en el grafico, y bueno 10 eran muy pocas

figure;
contour(xc, yc, T', niveles, 'LineWidth', 1.5);
colormap(turbo);
cb = colorbar;
ylabel(cb, 'Temperatura [°C]');
hold on;

% Se marca sobre el borde inferior (y=0) donde termina el flujo
% impuesto y empieza la zona aislada, para comparar contra la forma
% de las isotermas justo ahi.
plot([0  a1], [0 0], 'r', 'LineWidth', 4);
plot([a1 a ], [0 0], 'k', 'LineWidth', 4);

xlabel('x [m]'); ylabel('y [m]');
title('Isotermas - T(x,y)');
legend('', 'Flujo q_0 impuesto (y=0)', 'Borde aislado (y=0)', ...
       'Location', 'northoutside');
axis equal tight;
hold off;
print(gcf,'isotermas.png','-dpng');
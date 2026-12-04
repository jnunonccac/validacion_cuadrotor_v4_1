%% Alternativa de perturbacion del original - Inactiva
% Nsim=10000;
% randn('seed',1)
% noi=0.1*randn(1,Nsim);
% numd=1;
% dend=[1 -1];
% mu=filter(numd,dend,noi);

function [y1,u1] = simu4disc(Am,Bm,Cm,A,B,C,Nsim,K,Kob,sp,dis,xhat_ini,compensar)

%% 1. Dimensiones e inicializacion
[n1,n_in] = size(Bm);                    % Estados e inputs de la planta.
[m1,n] = size(C);                        % Salidas y estados aumentados.

y = zeros(m1,1);                        % Salida inicial del dron.
xm = zeros(n1,1);                       % Dron en el origen y en reposo.

if nargin < 12 || isempty(xhat_ini)
    xhat = zeros(n,1);                  % Inicializacion original.
else
    xhat = xhat_ini;                    % Inicializacion respecto a la referencia.
end
if nargin < 13
    compensar = true;                  % Las llamadas anteriores conservan la ley original.
end

%% 2. Simulacion discreta original
for kk = 1:Nsim
    u = -K*xhat(1:n1,1);               % Realimentacion de estados estimados.
    if compensar
        u = u-xhat(n1+1:n1+n_in,1);    % Compensacion de la perturbacion estimada.
    end

    xhat = A*xhat + B*u ...
         + Kob*(y-sp(:,kk)-C*xhat);     % Observador con error de seguimiento.

    u1(1:n_in,kk) = u;                  % Entrada actual.
    y1(1:m1,kk) = y;                    % Salida antes de avanzar la planta.

    xm = Am*xm + Bm*(u+dis(:,kk));      % Evolucion de la planta perturbada.
    y = Cm*xm;                          % Nueva salida.
end
end

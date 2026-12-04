%% 1. Trayectoria recta (Steep) - Comparacion LQR con observador
% Azul: ganancias originales y estimacion inicial cero, prueba_original=0.
% Negro: ganancias automaticas e inicializacion para la rampa, prueba_modificada=1.
% La planta fisica comienza en cero en ambos casos; el observador permanece activo.
% MPC y robustez son bloques de este Main que se activan con true.
% Se utilizan am4obs.m y nuestra simu4disc.m con el argumento xhat_ini.
% El nombre Steep es el del original; la referencia utilizada es una rampa.
clc;
clear all;


%% 2. Parámetros físicos
m = 0.5;                                     % Masa [kg].
g = 9.80122;                                 % Gravedad usada en el original [m/s^2].

Ix = 7.5E-3;                                % Inercia alrededor de x_B [kg*m^2].
Iy = 7.5E-3;                                % Inercia alrededor de y_B [kg*m^2].
Iz = 1.3E-2;                                % Inercia alrededor de z_B [kg*m^2].

dx = 0; dy = 0; dz = 0;                     % Fuerzas externas en x, y, z [N].
kx = 0.25; ky = 0.25; kz = 0.25;            % Coeficientes de arrastre [kg/s].

%% 3. Modelo no lineal completo - Bloque desactivado del original
%{
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12     % [x y z vx vy vz phi theta psi p q r].
syms u1 u2 u3 u4                                 % [T tau_phi tau_theta tau_psi].

xdot1 = x4;                                     % Velocidad en x.
xdot2 = x5;                                     % Velocidad en y.
xdot3 = x6;                                     % Velocidad en z.

xdot4 = (u1/m)*(cos(x9)*sin(x8)*cos(x7) ...
      + sin(x9)*sin(x7)) - kx*x4/m + dx/m;       % Aceleración en x.

xdot5 = (u1/m)*(sin(x9)*sin(x8)*cos(x7) ...
      - cos(x9)*sin(x7)) - ky*x5/m + dy/m;       % Aceleración en y.

xdot6 = (u1/m)*cos(x8)*cos(x7) ...
      - g - kz*x6/m + dz/m;                     % Aceleración en z.

xdot7 = x10 + x11*sin(x7)*tan(x8) ...
      + x12*cos(x7)*tan(x8);                    % Derivada de phi.

xdot8 = x11*cos(x7) - x12*sin(x7);               % Derivada de theta.

xdot9 = (sin(x7)*x11 + cos(x7)*x12)/cos(x8);     % Derivada de psi.

xdot10 = u2/Ix + ((Iy-Iz)/Ix)*x11*x12;           % Derivada de p; signo corregido.
xdot11 = u3/Iy + ((Iz-Ix)/Iy)*x10*x12;           % Derivada de q; signo corregido.
xdot12 = u4/Iz + ((Ix-Iy)/Iz)*x10*x11;           % Derivada de r; signo corregido.

xdot = [xdot1 xdot2 xdot3 xdot4 xdot5 xdot6 ...
        xdot7 xdot8 xdot9 xdot10 xdot11 xdot12].';    % Vector de derivadas.

x = [x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12].';     % Vector de estados.
u = [u1 u2 u3 u4].';                                % Entradas en columna.
y = [x1 x2 x3 x7 x8 x9].';                          % Seis salidas del bloque original.
%}

%% 4. Modelo simplificado - Bloque utilizado por el programa
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12     % [x y z vx vy vz phi theta psi p q r].
syms u1 u2 u3 u4                                 % Empuje [N] y tres torques [N*m].

xdot1 = x4;                                     % Velocidad en x.
xdot2 = x5;                                     % Velocidad en y.
xdot3 = x6;                                     % Velocidad en z.

xdot4 = (u1/m)*(x8 + x9*x7) - kx*x4/m;          % Aceleración en x.
xdot5 = (u1/m)*(x9*x8 - x7) - ky*x5/m;          % Aceleración en y.
xdot6 = u1/m - g - kz*x6/m;                     % Aceleración en z.

xdot7 = x10 + x11*x7*x8 + x12*x8;               % Derivada de phi.
xdot8 = x11 - x12*x7;                          % Derivada de theta.
xdot9 = x7*x11 + x12;                          % Derivada de psi.

xdot10 = u2/Ix + ((Iy-Iz)/Ix)*x11*x12;          % Derivada de p; signo corregido.
xdot11 = u3/Iy + ((Iz-Ix)/Iy)*x10*x12;          % Derivada de q; signo corregido.
xdot12 = u4/Iz + ((Ix-Iy)/Iz)*x10*x11;          % Derivada de r; signo corregido.

xdot = [xdot1 xdot2 xdot3 xdot4 xdot5 xdot6 ...
        xdot7 xdot8 xdot9 xdot10 xdot11 xdot12].';    % Vector de derivadas.

x = [x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12].';     % Doce estados.
u = [u1 u2 u3 u4].';                                % Cuatro entradas.

% y = [x1 x2 x3 x9].';                      % Alternativa comentada del original.
y = [x1 x2 x3 x9].';                           % Salidas utilizadas: [x y z yaw]'.

[x_size, aux] = size(x);                       % Número de estados: 12.
[y_size, aux] = size(y);                       % Número de salidas: 4.
[u_size, aux] = size(u);                       % Número de entradas: 4.

%% 5. Cálculo simbólico del equilibrio - Comprobación desactivada
% xdot = subs(xdot,[u1 u2 u3 u4],[m*g 0 0 0]); % Sustituye el empuje de equilibrio.
% [e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11,e12] = solve( ...
%     xdot,[x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12]); % Busca estados de equilibrio.
% ue = [m*g 0 0 0].';                         % Entrada de equilibrio.
% xe = [x1 x2 x3 0 0 0 0 0 0 0 0 0].';     % Reposo nivelado en cualquier posición.

%% 6. Linealización mediante jacobianos
ue = [m*g 0 0 0].';                            % Empuje mg y torques nulos.
xe = [x1 x2 x3 0 0 0 0 0 0 0 0 0].';         % Equilibrio con posición constante.

JA = jacobian(xdot, x.');                      % Derivadas respecto a los estados.
JB = jacobian(xdot, u.');                      % Derivadas respecto a las entradas.
JC = jacobian(y, x.');                         % Derivadas de las salidas.

A = double(subs(JA, [x;u], [xe;ue]));          % Matriz continua 12x12; unión vertical corregida.
B = double(subs(JB, [x;u], [xe;ue]));          % Matriz continua 12x4.
C = double(subs(JC, [x;u], [xe;ue]));          % Matriz de salidas 4x12.

%% 7. Modelo lineal discreto
fs = 50;                                      % Frecuencia de muestreo [Hz].
Ts = 1/fs;                                    % Periodo de muestreo: 0.02 s.

sysc = ss(A, B, C, 0);                         % Modelo continuo en desviaciones del equilibrio.
sysd = c2d(sysc, Ts, 'zoh');                   % Discretización con retención de orden cero.

Am = sysd.A;                                  % Matriz de estados de la planta discreta.
Bm = sysd.B;                                  % Matriz de entradas de la planta discreta.
Cm = sysd.C;                                  % Matriz de salidas de la planta discreta.

%% 8. Duracion y ensayos independientes
N_sim = 18*fs;                               % 900 muestras, como en la recta original.
ejecutar_robustez = true;                    % true: ejecuta las pruebas de masa e inercia del apartado 26.
solo_validacion_nominal = true;             % Grafica y exporta la validacion. false: comparacion anterior.
comparar_arranque_suave = true;             % Ensayo adicional de la recta con la misma sintonia.
comparar_compensacion_DOB = true;           % Ensayos controlados con la compensacion encendida y apagada.
distancia_suave_por_eje = 14;              % Distancia [m] del ensayo adicional en x, y y z.
semilla_perturbacion = 1;                    % Semilla del generador original de ruido.


%% 9. Perturbacion original de la recta - Compartida por ambos casos
randn('seed',semilla_perturbacion);                             % Semilla y generador del archivo recibido.
noi = 0.1*randn(1,N_sim);                    % Ruido gaussiano original, de desviacion estandar 0.1.
numd = 1;                                  % Numerador original del paseo aleatorio.
dend = [1 -1];                             % dis(k)=dis(k-1)+noi(k), como en el caso Steep.
dis = filter(numd,dend,noi);                 % Realizacion escalar de la perturbacion original.
dis = repmat(dis,u_size,1);                 % Mismo historial en los cuatro canales: N y N*m segun el canal.

% randn('seed',1);                        % Duplicado original inactivo: la semilla ya esta fijada.
% noi = 0.1*randn(1,N_sim);              % Duplicado inactivo: se usa el historial compartido.
% numd = [0 0.0122 -0.0122];            % Alternativa original de otros ensayos; inactiva en la recta.
% dend = [1 -1.9905 0.9994];            % Filtro alternativo; aqui se conserva el paseo aleatorio.
% dis = filter(numd,dend,noi);           % Solo se usaria al cambiar el generador del ensayo.
% disturbance = -0.2*[zeros(1,N_sim/2) ones(1,N_sim/2)]; % Alternativa escalon original; inactiva.


%% 10. Referencia recta original - Se construye fuera del MPC
sp = zeros(1,N_sim);                        % Reserva de la referencia de posicion x.
sp_y = zeros(1,N_sim);                      % Reserva de la referencia de posicion y.
sp_z = zeros(1,N_sim);                      % Reserva de la referencia de posicion z.
rpitch = zeros(1,N_sim);                    % Nombre heredado: representa yaw, no pitch.
for k = 1:N_sim
    sp(k) = 0.5*k;                         % Rampa original de x: 0.5 m por muestra, equivalente a 25 m/s.
    sp_y(k) = 0.5*k;                       % Misma rampa original para y.
    sp_z(k) = 0.5*k;                       % Misma rampa original para z.
    rpitch(k) = 0;                         % Referencia yaw del archivo recto recibido [rad].
end
rx = sp;                                   % Misma referencia x para los bloques DOB y MPC.
ry = sp_y;                                 % Misma referencia y para los bloques DOB y MPC.
rz = sp_z;                                 % Misma referencia z para los bloques DOB y MPC.
r = [rx;ry;rz;rpitch];                     % Referencia vectorial [x;y;z;yaw], de dimension 4xN_sim.
p = 1:N_sim;                               % Numero de muestra utilizado en todas las figuras.

% sp(k) = sin(0.05*k);                   % Referencia alternativa del cilindro; inactiva en la recta.
% sp_y(k) = cos(0.05*k);                 % Se usaria junto con las demas referencias del cilindro.
% sp_z(k) = 0.1*k;                       % Ascenso alternativo del cilindro; inactivo.
% Conic curve: ellipse, parabola and hyperbola. % Comentario del autor conservado; corresponde a otro ensayo.
% sp(k) = 0.005*k*sin(0.05*k);           % Referencia alternativa del cono; inactiva.
% sp_y(k) = 0.005*k*cos(0.05*k);         % Referencia alternativa del cono; inactiva.
% sp_z(k) = 0.1*k;                       % Ascenso del bloque conico alternativo; inactivo.
% rpitch(k) = 45*pi/180;                 % Yaw alternativo original; el caso recto recibido usa cero.
% rrow(k) = 45*pi/180;                   % Inactivo: no existe una salida rrow en el modelo actual.
% rroll(k) = 45*pi/180;                  % Inactivo: roll no pertenece al vector de salidas.
% rx(k) = 1*k;                          % Rampa alternativa original de otra pendiente.
% ry(k) = 1*k;                          % Se usaria junto con las referencias de ese otro ensayo.
% rz(k) = 1*k;                          % Rampa alternativa original; no se aplica.
% rx(k) = sin(0.05*k);                   % Alternativa inactiva: no se mezcla el cilindro con la recta.
% ry(k) = cos(0.05*k);                   % Alternativa inactiva: MPC y DOB comparten ahora la misma recta.
% rz(k) = 0.1*k;                         % Alternativa del cilindro; inactiva en este archivo.

%% 11. Pesos originales - Caso azul y base interna de la busqueda
Qc_ref = eye(12);                           % Pesos originales de los doce estados de la planta.
Rc_ref = eye(4);                            % Pesos originales de las cuatro entradas de control.
Qob_ref = eye(20);                          % Pesos originales de los veinte estados del observador.
Rob_ref = eye(4);                           % Pesos originales del diseno dual del observador.

%% 12. Pesos manuales anteriores - Todos comentados y sin efecto
% Estos ensayos se conservan para explicar el trabajo previo; no se ejecutan.
% La curva negra usa la busqueda de los apartados 18 y 19, no estas diagonales.
% Qc = diag([3 3 1 0.1 0.1 1 10 10 1 1 1 1]); % Ajuste manual inicial; inactivo.
% Rc = eye(4);                           % Peso manual anterior; el activo es Rc_ref.
% Qob = diag([ones(1,12),100*ones(1,8)]); % Ajuste manual anterior del observador; inactivo.
% Rob = eye(4);                          % Peso dual anterior; el activo es Rob_ref.
% if prueba == 2                         % Selector manual anterior; completamente desactivado.
%     Qc = diag([10 10 10 1 1 1 10 10 1 1 1 1]); % Ajuste manual moderado; inactivo.
% elseif prueba == 3                     % Segunda alternativa manual; desactivada.
%     Qc = diag([100 100 100 10 10 10 100 100 1 1 1 1]); % Ajuste manual exigente; inactivo.
% elseif prueba == 4                     % Tercera alternativa manual; desactivada.
%     Qc = diag([200 300 100 3 3 10 10 30 1 1 1 1]); % Ajuste manual del arranque; inactivo.
% end
% K = [0 0 0 0 0 0 0 0 0 0 0 0];       % Ensayo antiguo inactivo: no tiene el tamano requerido.


%% 13. Modelos aumentados originales de la recta
Dmodel = [1 -2 1];                         % Modelo de doble integracion conservado del Steep original.
[Ax,Bx,Cx] = am4obs(Am,Bm,Cm,Dmodel);       % Modelo aumentado del observador, de veinte estados.
Dmodelz = [1 -2 1];                        % Segunda construccion del original: coincide con Dmodel.
[Az,Bz,Cz] = am4obs(Am,Bm,Cm,Dmodelz);     % En la recta, estas matrices coinciden con Ax,Bx,Cx.

%% 14. Ganancias originales - Se calculan una vez y no se sobrescriben
[K1,Px,Ex] = dlqr(Am,Bm,Qc_ref,Rc_ref);    % Realimentacion original LQR de la planta nominal.
[K1ob,Pob,Eob] = dlqr(Ax',Cx',Qob_ref,Rob_ref);    % Diseno original del observador mediante dualidad.
Kob = K1ob';                               % Ganancia original del observador de la recta.
[Kz,Pz,Ez] = dlqr(Am,Bm,Qc_ref,Rc_ref);    % Llamada vertical original; coincide con K1.
[Kzob,Poz,Eoz] = dlqr(Az',Cz',Qob_ref,Rob_ref);    % Diseno original del observador vertical.
Kob2 = Kzob';                              % Ganancia original del observador vertical.
K_ref = K1;                                % Copia protegida para el caso azul y la busqueda.
Kob_ref = Kob;                             % Copia protegida de la ganancia original de la recta.
Kob2_ref = Kob2;                           % Copia protegida de la ganancia vertical original.

rho_control = max(abs(eig(Am-Bm*K_ref)));    % Radio espectral del lazo de estados original.
rho_observador = max(abs(eig(Ax-Kob_ref*Cx)));    % Radio espectral del observador original.
if rho_control >= 1 || rho_observador >= 1
    error('El controlador o el observador original no tiene polos estables.');
end

%% 15. Caso original - prueba=0, estimacion inicial cero y ganancias originales
prueba_original = 0;                        % Identificador del caso azul; no apaga el observador.
xhat_ini_original = [];                     % Vacio: simu4disc inicia sus veinte estados estimados en cero.
[S_original,Y_original,U_original,X_original,Y_medida_original] = medir_sintonia( ...    % Simula y evalua el caso azul completo.
    Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_ref,Kob_ref,Kob2_ref, ...    % Planta y ganancias originales.
    r,dis,xhat_ini_original,Ts,m,g);         % Misma referencia, perturbacion y planta fisica en cero.


%% 15a. Validacion nominal y ensayo adicional de la recta
if solo_validacion_nominal
    config.trayectoria = 'recta';
    config.prueba = prueba_original;
    config.semilla = semilla_perturbacion;
    config.Ts = Ts;                           % Tiempo de muestreo [s].
    config.t = (0:N_sim-1)*Ts;                % Y y X se registran antes de actualizar la planta.
    config.r = r;                            % Referencia [x;y;z;yaw] en m y rad.
    config.ruido = noi;                       % Secuencia generada antes del filtro.
    config.filtro_num = numd;
    config.filtro_den = dend;
    config.m = m;                             % Masa de diseno [kg].
    config.g = g;
    config.inercia = [Ix Iy Iz];
    config.arrastre = [kx ky kz];
    config.modelo_continuo = struct('A',A,'B',B,'C',C);
    config.modelo_discreto = struct('A',Am,'B',Bm,'C',Cm);
    config.observador_xy = struct('A',Ax,'B',Bx,'C',Cx,'D',Dmodel,'L',Kob_ref);
    config.observador_z = struct('A',Az,'B',Bz,'C',Cz,'D',Dmodelz,'L',Kob2_ref);
    config.K = K_ref;
    config.Qc = Qc_ref;
    config.Rc = Rc_ref;
    config.Qob = Qob_ref;
    config.Rob = Rob_ref;
    config.x0 = zeros(size(Am,1),1);
    config.xhat0_xy = zeros(size(Ax,1),1);
    config.xhat0_z = zeros(size(Az,1),1);
    config.programa = mfilename;
    config.version_matlab = version;
    config.control_toolbox = ver('control');
    config.symbolic_toolbox = ver('symbolic');

    ensayo = struct('nombre','nominal','m',m,'inercia',[Ix Iy Iz], ...
        'A',Am,'B',Bm,'C',Cm,'dis',dis,'X',X_original, ...
        'Y',Y_medida_original,'U',U_original,'S',S_original);
    carpeta_resultados = fullfile(fileparts(mfilename('fullpath')),'resultados_validacion');
    guardar_validacion_nominal(config,ensayo,carpeta_resultados);

    if comparar_arranque_suave || comparar_compensacion_DOB
        % Avance quintico con velocidad y aceleracion nulas al inicio y al final.
        config_suave = config;
        config_suave.duracion_avance_s = config.t(end);
        config_suave.distancia_por_eje_m = distancia_suave_por_eje;
        fraccion_tiempo = config.t/config_suave.duracion_avance_s;
        avance = 10*fraccion_tiempo.^3-15*fraccion_tiempo.^4+6*fraccion_tiempo.^5;
        config_suave.r(1:3,:) = ones(3,1)*(distancia_suave_por_eje*avance);
    end
    if comparar_arranque_suave
        [S_suave,~,U_suave,X_suave,Y_suave] = medir_sintonia( ...
            Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_ref,Kob_ref,Kob2_ref, ...
            config_suave.r,dis,xhat_ini_original,Ts,m,g);
        ensayo_suave = ensayo;
        ensayo_suave.nombre = 'arranque_suave';
        ensayo_suave.X = X_suave;
        ensayo_suave.Y = Y_suave;
        ensayo_suave.U = U_suave;
        ensayo_suave.S = S_suave;
        guardar_validacion_nominal(config_suave,ensayo_suave,carpeta_resultados);
        graficar_validacion(config,ensayo,config_suave,ensayo_suave);
    else
        graficar_validacion(config,ensayo);
    end
    if comparar_compensacion_DOB
        comparar_escenarios_DOB(config_suave,ensayo,@medir_sintonia,carpeta_resultados);
    end
    return
end

%% 16. Caso modificado - prueba=1, inicializacion para la referencia recta
prueba_modificada = 1;                      % Caso negro: se calcula junto con el caso original azul.
xhat_ini_modificado = [];                   % Reserva del vector de inicializacion aumentada.
if prueba_modificada ~= 0                   % Activa la inicializacion modificada para la rampa.
    pendiente = r(:,2)-r(:,1);              % Incremento original por muestra: [0.5;0.5;0.5;0].
    termino0 = r(:,1)-pendiente;            % Termino constante de r(k)=pendiente*k+termino0.
    Mcte = [eye(x_size)-Am, -Bm; ...        % Ecuaciones discretas de la planta para la referencia rampa.
            Cm, zeros(y_size,u_size)];     % Condiciones que deben cumplir sus cuatro salidas.
    sol_pend = Mcte \ [zeros(x_size,1);pendiente];    % Coeficientes de la pendiente del estado y la entrada.
    sol_cte = Mcte \ [-sol_pend(1:x_size);termino0];    % Coeficientes constantes del estado y la entrada.
    xr_ini = sol_pend(1:x_size) ...         % Componente de rampa del estado de referencia en k=1.
           + sol_cte(1:x_size);            % Componente constante del estado de referencia inicial.
    ur_ini = sol_pend(x_size+1:end) ...    % Componente de rampa de la entrada de referencia en k=1.
           + sol_cte(x_size+1:end);        % Componente constante de la entrada de referencia inicial.
    ur_ant = sol_cte(x_size+1:end);        % Entrada de referencia en la muestra anterior, k=0.
    xhat_ini_modificado = [-xr_ini;-ur_ini;-ur_ant];    % Vector aumentado utilizado en las pruebas de la recta.
end

%% 17. Base de la busqueda - Ganancias originales con el mismo arranque modificado
% Se conserva el criterio anterior: durante la busqueda solo cambian los pesos.
% Esta base interna tiene prueba=1; no sustituye el caso azul de prueba=0.
[S_ref,Y_ref] = medir_sintonia( ...          % Evalua la base interna de la sintonizacion automatica.
    Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_ref,Kob_ref,Kob2_ref, ...    % Usa las ganancias originales.
    r,dis,xhat_ini_modificado,Ts,m,g);       % Usa el mismo arranque que todos los candidatos automaticos.

%% 18. Busqueda automatica de K - Rejilla y criterios del archivo recibido
Qc_opt = Qc_ref;                            % Respaldo: conserva los pesos originales si no hay mejora admitida.
K_opt = K_ref;                              % Respaldo de la ganancia LQR automatica.
S_K = S_ref;                               % Metricas del mejor candidato de K hasta el momento.
tol = 1e-7;                                % Tolerancia numerica original de la comparacion.
for qp = [1 3 10 30 100]                    % Recorre los pesos de posicion x e y.
    for qv = [0.1 1 3 10]                  % Recorre los pesos de velocidad vx y vy.
        for qa = [0.1 1 10 100]            % Recorre los pesos de roll y pitch.
            for qw = [0.1 1 10]            % Recorre los pesos de velocidades p y q.
                Qc_c = diag([qp qp 1 qv qv 1 qa qa 1 qw qw 1]);    % Orden: x y z vx vy vz phi theta psi p q r.
                K_c = dlqr(Am,Bm,Qc_c,Rc_ref);    % Calcula la ganancia correspondiente al candidato.
                if max(abs(eig(Am-Bm*K_c))) >= 1    % Comprueba la estabilidad lineal nominal.
                    continue;              % Descarta el candidato cuyo lazo de estados no es estable.
                end
                S_c = medir_sintonia( ...    % Simula el candidato con los dos observadores originales.
                    Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_c,Kob_ref,Kob2_ref, ...    % Solo cambia K en esta etapa.
                    r,dis,xhat_ini_modificado,Ts,m,g);    % Mantiene la misma inicializacion y perturbacion.
                if cumple_sintonia(S_c,S_ref,tol) && ...    % Aplica los criterios originales de admision.
                   S_c.Einicio < S_K.Einicio-tol    % Exige menor RMS durante los primeros dos segundos.
                    Qc_opt = Qc_c;         % Guarda los pesos del nuevo candidato admitido.
                    K_opt = K_c;           % Guarda la ganancia LQR seleccionada por la busqueda.
                    S_K = S_c;             % Actualiza las metricas del mejor candidato admitido.
                end
            end
        end
    end
end

%% 19. Busqueda automatica de Kob y Kob2 - Mantiene fija K_opt
Qob_opt = Qob_ref;                          % Respaldo: pesos originales del observador.
Kob_opt = Kob_ref;                          % Respaldo: ganancia original de la recta.
Kob2_opt = Kob2_ref;                        % Respaldo: ganancia vertical original.
S_opt = S_K;                               % Inicia con el resultado de la busqueda de K.
for qd = [1 3 10 30 100]                    % Recorre los pesos aumentados de perturbacion.
    Qob_c = diag([ones(1,12),qd*ones(1,8)]);    % Los primeros doce pesos permanecen en uno.
    Kob_c = dlqr(Ax',Cx',Qob_c,Rob_ref)';    % Ganancia candidata del observador de la recta.
    Kob2_c = dlqr(Az',Cz',Qob_c,Rob_ref)';    % Ganancia candidata del observador vertical.
    if max(abs(eig(Ax-Kob_c*Cx))) >= 1 || ...    % Estabilidad nominal del observador de la recta.
       max(abs(eig(Az-Kob2_c*Cz))) >= 1     % Estabilidad nominal del observador vertical.
        continue;                          % Descarta el candidato si alguno de los observadores es inestable.
    end
    S_c = medir_sintonia( ...               % Simula los observadores candidatos con K_opt fija.
        Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_opt,Kob_c,Kob2_c, ...    % Mantiene las matrices aumentadas originales.
        r,dis,xhat_ini_modificado,Ts,m,g);    % Conserva el arranque del caso negro.
    if cumple_sintonia(S_c,S_ref,tol) && ...    % Conserva los criterios de admision del archivo recibido.
       S_c.Einicio <= S_K.Einicio+tol && ...    % Evita empeorar el inicio logrado al ajustar K.
       S_c.Eposterior < S_opt.Eposterior-tol    % Exige menor RMS a partir de los ocho segundos.
        Qob_opt = Qob_c;                    % Guarda los pesos seleccionados del observador.
        Kob_opt = Kob_c;                    % Guarda la ganancia seleccionada de la recta.
        Kob2_opt = Kob2_c;                  % Guarda la ganancia vertical seleccionada.
        S_opt = S_c;                        % Guarda las metricas del candidato admitido.
    end
end

%% 20. Resultado negro - Ganancias automaticas y arranque modificado
[S_modificado,Y_modificado,U_modificado] = medir_sintonia( ...    % Simulacion definitiva del caso negro.
    Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_opt,Kob_opt,Kob2_opt, ...    % Ganancias realmente seleccionadas por la busqueda.
    r,dis,xhat_ini_modificado,Ts,m,g);       % Inicializacion para la rampa y misma perturbacion del caso azul.
u_total_original = U_original;              % Copia de las entradas originales respecto del equilibrio.
u_total_original(1,:) = U_original(1,:)+m*g;    % Convierte delta_T original en empuje total [N].
u_total_modificado = U_modificado;          % Copia de las entradas modificadas respecto del equilibrio.
u_total_modificado(1,:) = U_modificado(1,:)+m*g;    % Convierte delta_T modificado en empuje total [N].

%% 21. Pesos encontrados y comparacion numerica de los dos casos dibujados
Caso = {'Original: prueba=0';'Modificado: prueba=1'};    % Cada fila corresponde a una curva dibujada.
RMS_inicio_m = [S_original.Einicio;S_modificado.Einicio];    % Error espacial RMS en los primeros dos segundos.
RMS_posterior_m = [S_original.Eposterior;S_modificado.Eposterior];    % Error espacial RMS a partir de ocho segundos.
Torque_max_Nm = [S_original.TauMax;S_modificado.TauMax];    % Maximo torque de cada simulacion.
Angulo_max_deg = [S_original.AnguloMax;S_modificado.AnguloMax];    % Metrica ya utilizada por el filtro original.
disp(table(Caso,RMS_inicio_m,RMS_posterior_m,Torque_max_Nm,Angulo_max_deg));    % Resume los dos casos comparados.
disp('Diagonal de Qc seleccionada automaticamente para la curva negra:');    % Identifica los pesos activos del LQR.
disp(diag(Qc_opt)');                        % Muestra los pesos calculados por la rejilla, no los manuales.
disp('Diagonal de Qob seleccionada automaticamente para la curva negra:');    % Identifica los pesos del observador.
disp(diag(Qob_opt)');                       % Muestra los pesos seleccionados para los dos observadores.

%% 22. Figura 1 - Seguimiento x, y, z de los dos casos
figure;
nombres_ejes = {'x (m)','y (m)','z (m)'};    % Etiquetas correspondientes a las tres posiciones.
for eje = 1:3                              % Dibuja los mismos dos casos en los tres ejes.
    subplot(3,1,eje);
    plot(p,r(eje,:),'r','LineWidth',1);      % Rojo: referencia compartida por ambas simulaciones.
    hold on;
    plot(p,Y_original(eje,:),'b','LineWidth',1);    % Azul: ganancias originales y observador inicialmente cero.
    plot(p,Y_modificado(eje,:),'k','LineWidth',1);    % Negro: ganancias automaticas e inicializacion modificada.
    grid on;
    box on;
    xlabel('Muestra');
    ylabel(nombres_ejes{eje});
    legend('Referencia','Original: prueba=0','Modificado: prueba=1','Location','best');
end

%% 23. Figura 2 - Seguimiento del eje y, conservado del archivo recibido
figure;
plot(p,r(2,:),'r','LineWidth',1);            % Rojo: referencia de posicion y.
hold on;
plot(p,Y_original(2,:),'b','LineWidth',1);    % Azul: caso original con estimacion inicial cero.
plot(p,Y_modificado(2,:),'k','LineWidth',1);    % Negro: caso modificado con ganancias automaticas.
grid on;
box on;
xlabel('Muestra');
ylabel('y (m)');
legend('Referencia','Original: prueba=0','Modificado: prueba=1','Location','best');

%% 24. Figura 3 - Trayectoria espacial de los dos casos
figure;
plot3(r(1,:),r(2,:),r(3,:),'r','LineWidth',1);    % Rojo: trayectoria recta de referencia.
hold on;
plot3(Y_original(1,:),Y_original(2,:),Y_original(3,:),'b','LineWidth',1);    % Azul: XYZ del caso original.
plot3(Y_modificado(1,:),Y_modificado(2,:),Y_modificado(3,:),'k','LineWidth',1);    % Negro: XYZ del caso modificado.
grid on;
box on;
xlabel('x (m)');
ylabel('y (m)');
zlabel('z (m)');
legend('Referencia','Original: prueba=0','Modificado: prueba=1','Location','best');
view(3);

%% 25. Robustez - Bloque independiente, se activa con ejecutar_robustez=true
if ejecutar_robustez                       % Cambia la planta y conserva las ganancias nominales de cada caso.
    parametros = [0.7*m, Ix, Iy, Iz; ...    % A: masa reducida un 30 %.
                  m, 0.85*Ix, 0.85*Iy, 0.85*Iz];    % B: inercias reducidas un 15 %.
    N_sim = size(r,2);                     % Mantiene la duracion del seguimiento nominal.
    y_size = size(Cm,1);                   % Numero de salidas de la planta ensayada.
    u_size = size(Bx,2);                   % Numero de canales de entrada de la planta ensayada.
    resultado_robustez.parametros = parametros;             % Guarda los parametros fisicos utilizados en cada prueba.
    resultado_robustez.Y_original = cell(1,size(parametros,1));    % Reserva las respuestas con ganancias originales.
    resultado_robustez.Y_modificado = cell(1,size(parametros,1));    % Reserva las respuestas con ganancias automaticas.
    titulos = {'A: masa reducida un 30 %','B: inercias reducidas un 15 %'};    % Casos originales recibidos.
    figure;
    for caso = 1:size(parametros,1)         % Recorre los cambios de planta sin recalcular las ganancias.
        m_p = parametros(caso,1);          % Masa de la planta ensayada.
        Ix_p = parametros(caso,2);         % Inercia ensayada alrededor de x.
        Iy_p = parametros(caso,3);         % Inercia ensayada alrededor de y.
        Iz_p = parametros(caso,4);         % Inercia ensayada alrededor de z.
        Ac_p = sysc.A;                    % Copia la matriz continua nominal.
        Bc_p = sysc.B;                    % Copia la matriz continua nominal de entradas.
        Ac_p(4:6,4:6) = -diag([kx ky kz])/m_p;    % Actualiza el arrastre para la masa ensayada.
        Bc_p(6,1) = 1/m_p;                % Actualiza el efecto del empuje para la masa ensayada.
        Bc_p(10:12,2:4) = diag(1./[Ix_p Iy_p Iz_p]);    % Actualiza el efecto de los torques.
        sys_p = c2d(ss(Ac_p,Bc_p,Cm,zeros(y_size,u_size)),Ts,'zoh');    % Discretiza solo la planta cambiada.
        dis_p = dis;                      % En la recta, dis ya tiene cuatro filas; conserva el mismo historial.
        dis_p(1,:) = dis_p(1,:)+(m-m_p)*g;    % Incluye la diferencia del empuje de equilibrio.
        [~,~,~,~,Y_p0] = medir_sintonia(sys_p.A,sys_p.B,Cm,Ax,Bx,Cx,Az,Bz,Cz, ...
            K_ref,Kob_ref,Kob2_ref,r,dis_p,xhat_ini_original,Ts,m,g); % Mismos dos observadores del ensayo nominal.
        [~,~,~,~,Y_p1] = medir_sintonia(sys_p.A,sys_p.B,Cm,Ax,Bx,Cx,Az,Bz,Cz, ...
            K_opt,Kob_opt,Kob2_opt,r,dis_p,xhat_ini_modificado,Ts,m,g); % Mismos dos observadores del ensayo nominal.
        resultado_robustez.Y_original{caso} = Y_p0;         % Guarda la respuesta original de esta planta.
        resultado_robustez.Y_modificado{caso} = Y_p1;      % Guarda la respuesta modificada de esta planta.
        subplot(1,size(parametros,1),caso);
        plot(1:N_sim,r(2,:),'r','LineWidth',1);    % Rojo: referencia de posicion y.
        hold on;
        plot(1:N_sim,Y_p0(2,:),'b','LineWidth',1);    % Azul: ganancias originales e inicio cero.
        plot(1:N_sim,Y_p1(2,:),'k','LineWidth',1);    % Negro: ganancias automaticas e inicio modificado.
        grid on;
        box on;
        xlabel('Muestra');
        ylabel('y (m)');
        title(titulos{caso});             % Identifica el cambio fisico aplicado a la planta.
        legend('Referencia','Original: prueba=0','Modificado: prueba=1','Location','best');
    end
end

%% Funciones locales - Evaluacion y admision de los candidatos automaticos
function [S,Y,U,X,Y_medida] = medir_sintonia(Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz, ...    % Evalua la misma simulacion del archivo recibido.
    K,Kob,Kob2,r,dis,xhat_ini,Ts,m,g,compensar) % Recibe las ganancias y el arranque del caso que se evalua.
    if nargin < 19
        compensar = true;
    end
    N = size(r,2);                          % Numero de muestras de esta evaluacion.
    [Yxy,Uxy] = simu4disc(Am,Bm,Cm,Ax,Bx,Cx,N,K,Kob,r,dis,xhat_ini,compensar);  % Observador de la recta.
    [Yz,Uz] = simu4disc(Am,Bm,Cm,Az,Bz,Cz,N,K,Kob2,r,dis,xhat_ini,compensar);  % Observador vertical.
    Y = [Yxy(1:2,:);Yz(3,:)];              % Posiciones XYZ utilizadas por las figuras del Main corregido.
    Y_medida = [Y;Yxy(4,:)];            % Agrega la guinada de la simulacion lateral.
    U = [Uz(1,:);Uxy(2:4,:)];              % Empuje vertical y torques que corresponden a esas posiciones.
    X = zeros(12,N);                        % Reserva el historial de estados para las metricas originales.
    estado = zeros(12,1);                   % Planta fisica en cero, incluso si cambia la estimacion inicial.
    for k = 1:N                            % Reconstruye la planta lineal con el control aplicado.
        X(:,k) = estado;                   % Guarda el estado antes de avanzar, como hace simu4disc.
        estado = Am*estado+Bm*(U(:,k)+dis(:,k));    % Usa la misma perturbacion que la simulacion.
    end
    e = Y-r(1:3,:);                         % Error de seguimiento espacial de las tres posiciones.
    t = (0:N-1)*Ts;                         % Tiempo fisico correspondiente a las muestras almacenadas.
    S.Einicio = sqrt(mean(sum(e(:,t<2).^2,1)));    % RMS espacial durante los primeros dos segundos.
    S.Eposterior = sqrt(mean(sum(e(:,t>=8).^2,1)));    % RMS espacial desde los ocho segundos.
    S.TauMax = max(max(abs(U(2:4,:))));     % Maximo valor absoluto de los tres torques.
    S.AnguloMax = (180/pi)*max(max(abs(X(7:8,:))));    % Metrica angular conservada del filtro de busqueda.
    S.Tmax = max(m*g+U(1,:));               % Mayor empuje total del candidato.
    S.Tmin = min(m*g+U(1,:));               % Menor empuje total del candidato.
end

function ok = cumple_sintonia(S,B,tol)       % Mantiene los criterios del archivo recibido.
    ok = S.TauMax <= B.TauMax+tol && ...    % Evita aumentar el maximo torque respecto de la base interna.
         S.AnguloMax <= B.AnguloMax+tol && ...    % Evita aumentar la metrica angular de esa misma base.
         S.Tmax <= B.Tmax+tol && S.Tmin >= 0 && ...    % Conserva los criterios originales de empuje.
         S.Eposterior <= B.Eposterior+tol;    % Evita empeorar el error posterior de la base interna.
end

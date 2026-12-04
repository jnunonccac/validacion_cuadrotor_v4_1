%% 1. Trayectoria conica - Comparacion LQR con observador
% Azul: ganancias originales y estimacion inicial cero, prueba_original=0.
% Negro: ganancias automaticas e inicializacion para el cono, prueba_modificada=1.
% La planta fisica comienza en cero en ambos casos; el observador permanece activo.
% MPC y robustez son bloques de este Main que se activan con true.
% Se utilizan am4obs.m y nuestra simu4disc.m con el argumento xhat_ini.
% La comparacion cambia inicializacion y ganancias al mismo tiempo.
clc;
clear all;
%% 2. Parametros fisicos
m = 0.5;                                     % Masa del dron [kg].
g = 9.80122;                                 % Gravedad utilizada en el original [m/s^2].

Ix = 7.5E-3;                                % Inercia alrededor de x_B [kg*m^2].
Iy = 7.5E-3;                                % Inercia alrededor de y_B [kg*m^2].
Iz = 1.3E-2;                                % Inercia alrededor de z_B [kg*m^2].

dx = 0; dy = 0; dz = 0;                     % Fuerzas externas del modelo no lineal [N].
kx = 0.25; ky = 0.25; kz = 0.25;            % Coeficientes de arrastre [kg/s].

% x = [x y z vx vy vz roll pitch yaw p q r]; % Orden original de los estados.
% u = [T tau_phi tau_theta tau_psi];         % Entradas del modelo no lineal.

%% 3. Modelo no lineal completo - Bloque original desactivado
%{
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12    % Estados simbolicos.
syms u1 u2 u3 u4                                % Empuje y tres torques.

xdot1 = x4;                                     % Velocidad en x.
xdot2 = x5;                                     % Velocidad en y.
xdot3 = x6;                                     % Velocidad en z.

xdot4 = (u1/m)*(cos(x9)*sin(x8)*cos(x7) ...
      + sin(x9)*sin(x7)) - kx*x4/m + dx/m;      % Aceleracion en x.

xdot5 = (u1/m)*(sin(x9)*sin(x8)*cos(x7) ...
      - cos(x9)*sin(x7)) - ky*x5/m + dy/m;      % Aceleracion en y.

xdot6 = (u1/m)*cos(x8)*cos(x7) ...
      - g - kz*x6/m + dz/m;                    % Aceleracion en z.

xdot7 = x10 + x11*sin(x7)*tan(x8) ...
      + x12*cos(x7)*tan(x8);                   % Derivada de phi.

xdot8 = x11*cos(x7) - x12*sin(x7);              % Derivada de theta.
xdot9 = (sin(x7)*x11 + cos(x7)*x12)/cos(x8);    % Derivada de psi.

xdot10 = u2/Ix + ((Iy-Iz)/Ix)*x11*x12;          % Derivada de p; signo corregido.
xdot11 = u3/Iy + ((Iz-Ix)/Iy)*x10*x12;          % Derivada de q; signo corregido.
xdot12 = u4/Iz + ((Ix-Iy)/Iz)*x10*x11;          % Derivada de r; signo corregido.

xdot = [xdot1 xdot2 xdot3 xdot4 xdot5 xdot6 ...
        xdot7 xdot8 xdot9 xdot10 xdot11 xdot12].';    % Vector de derivadas.

x = [x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12].';     % Vector de estados.
u = [u1 u2 u3 u4].';                                % Entradas en columna.
y = [x1 x2 x3 x7 x8 x9].';                          % Seis salidas del bloque original.
%}

%% 4. Modelo simplificado - Bloque activo del original
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12    % [x y z vx vy vz phi theta psi p q r].
syms u1 u2 u3 u4                                % Empuje [N] y tres torques [N*m].

xdot1 = x4;                                     % Velocidad en x.
xdot2 = x5;                                     % Velocidad en y.
xdot3 = x6;                                     % Velocidad en z.

xdot4 = (u1/m)*(x8 + x9*x7) - kx*x4/m;          % Aceleracion en x.
xdot5 = (u1/m)*(x9*x8 - x7) - ky*x5/m;          % Aceleracion en y.
xdot6 = u1/m - g - kz*x6/m;                     % Aceleracion en z.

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

% y = [x1 x2 x3 x9].';                      % Duplicado comentado del original.
y = [x1 x2 x3 x9].';                           % Salidas utilizadas: [x y z yaw]'.

[x_size,aux] = size(x);                        % Numero de estados: 12.
[y_size,aux] = size(y);                        % Numero de salidas: 4.
[u_size,aux] = size(u);                        % Numero de entradas: 4.

%% 5. Equilibrio simbolico - Bloque original desactivado
% xdot = subs(xdot,[u1 u2 u3 u4],[m*g 0 0 0]); % Comprobacion simbolica opcional.
% [e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11,e12] = solve( ...
%     xdot,[x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12]); % Busqueda de equilibrios.
% ue = [m*g 0 0 0].';                        % Inactivo: se define directamente abajo.
% xe = [x1 x2 x3 0 0 0 0 0 0 0 0 0].';     % Reposo nivelado en cualquier posicion.

%% 6. Linealizacion mediante jacobianos
ue = [m*g 0 0 0].';                            % Empuje de equilibrio y torques nulos.
xe = [x1 x2 x3 0 0 0 0 0 0 0 0 0].';         % Estado de equilibrio.

JA = jacobian(xdot,x.');                       % Derivadas respecto a los estados.
JB = jacobian(xdot,u.');                       % Derivadas respecto a las entradas.
JC = jacobian(y,x.');                          % Derivadas de las salidas.

A = double(subs(JA,[x;u],[xe;ue]));            % Concatenacion vertical corregida.
B = double(subs(JB,[x;u],[xe;ue]));            % Matriz continua de entradas.
C = double(subs(JC,[x;u],[xe;ue]));            % Matriz continua de salidas.

%% 7. Modelo lineal discreto
fs = 50;                                      % Frecuencia de muestreo [Hz].
Ts = 1/fs;                                    % Periodo de muestreo: 0.02 s.

sysc = ss(A,B,C,0);                            % Modelo continuo respecto del equilibrio.
sysd = c2d(sysc,Ts,'zoh');                    % Discretizacion con retencion de orden cero.

Am = sysd.A;                                  % Matriz discreta de estados.
Bm = sysd.B;                                  % Matriz discreta de entradas.
Cm = sysd.C;                                  % Matriz discreta de salidas.

%% 8. Duracion y ensayos independientes
% N_sim = 9*fs;                             % Variante previa de 450 muestras.
N_sim = 18*fs;                               % 900 muestras, como en el suplemento y el manuscrito.
ejecutar_robustez = false;                   % true: ejecuta las pruebas de masa e inercia del apartado 26.
solo_validacion_nominal = true;             % Grafica y exporta la validacion. false: comparacion anterior.
comparar_compensacion_DOB = true;           % Comparacion controlada de la trayectoria suave.
semilla_perturbacion = 1;                    % Semilla del generador original de ruido.
parametros_robustez = [0.70*m, Ix, Iy, Iz; ... % A: masa reducida un 30 %.
                      m, 0.85*[Ix Iy Iz]];  % B: inercias reducidas un 15 %.

%% 9. Perturbacion original del cono, compartida por los dos casos
randn('seed',semilla_perturbacion);                             % Semilla conservada para repetir la perturbacion original.
noi = 0.1*randn(1,N_sim);                    % Ruido gaussiano del archivo recibido.
numd = [0 0.0122 -0.0122];                  % Numerador original del filtro de perturbacion.
dend = [1 -1.9905 0.9994];                  % Denominador original del filtro de perturbacion.
dis = filter(numd,dend,noi);                 % Realizacion original de la perturbacion.
dis = repmat(dis,u_size,1);                 % Un canal por entrada, con el mismo historial en los cuatro.

% randn('seed',1);                        % Duplicado original inactivo: ya se fijo la semilla.
% noi = 0.1*randn(1,N_sim);              % Duplicado inactivo: regenerarlo cambiaria el ensayo.
% numd = [0 0.0122 -0.0122];            % Duplicado del numerador activo.
% dend = [1 -1.9905 0.9994];            % Duplicado del denominador activo.
% dis = filter(numd,dend,noi);           % Duplicado inactivo: se comparte el historial ya creado.
% disturbance = -0.2*[zeros(1,N_sim/2) ones(1,N_sim/2)]; % Alternativa escalon; no se aplica.

%% 10. Referencia conica original - Se construye fuera del MPC
sp = zeros(1,N_sim);                        % Reserva de la referencia de posicion x.
sp_y = zeros(1,N_sim);                      % Reserva de la referencia de posicion y.
sp_z = zeros(1,N_sim);                      % Reserva de la referencia de posicion z.
rpitch = zeros(1,N_sim);                    % Nombre heredado: representa yaw, no pitch.
for k = 1:N_sim
    sp(k) = 0.005*k*sin(0.05*k);            % Posicion x con radio creciente, como en el archivo recibido.
    sp_y(k) = 0.005*k*cos(0.05*k);          % Posicion y con el mismo radio creciente.
    sp_z(k) = 0.1*k;                       % Ascenso original por muestra.
    rpitch(k) = 45*pi/180;                 % Referencia original de yaw [rad].
end
rx = sp;                                   % Misma referencia x para los bloques DOB y MPC.
ry = sp_y;                                 % Misma referencia y para los bloques DOB y MPC.
rz = sp_z;                                 % Misma referencia z para los bloques DOB y MPC.
r = [rx;ry;rz;rpitch];                     % Referencia vectorial [x;y;z;yaw], de dimension 4xN_sim.
p = 1:N_sim;                               % Numero de muestra utilizado en todas las figuras.

% sp(k) = 0.5*k;                         % Rampa alternativa original de la recta; inactiva en el cono.
% sp_y(k) = 0.5*k;                       % Referencia alternativa del caso recto; inactiva.
% sp_z(k) = 0.5*k;                       % Referencia alternativa del caso recto; inactiva.
% sp(k) = sin(0.05*k);                   % Alternativa del cilindro: radio constante; inactiva.
% sp_y(k) = cos(0.05*k);                 % Alternativa del cilindro: radio constante; inactiva.
% sp_z(k) = 0.1*k;                       % Ascenso del bloque alternativo; ya existe una referencia activa.
% Conic curve: ellipse, parabola and hyperbola. % Rotulo original conservado; las referencias activas trazan una espiral conica.
% rpitch(k) = 45*pi/180;                 % Duplicado original; yaw ya se define en el bloque activo.
% rrow(k) = 45*pi/180;                   % Inactivo: no existe una salida rrow en el modelo actual.
% rroll(k) = 45*pi/180;                  % Inactivo: roll no pertenece al vector de salidas.
% rx(k) = 1*k;                          % Rampa alternativa original de otro ensayo.
% ry(k) = 1*k;                          % Se usaria junto con las referencias de ese otro ensayo.
% rz(k) = 1*k;                          % Rampa alternativa original; inactiva en el cono.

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

%% 13. Modelos aumentados originales del cono
Dmodel = [1 -2*cos(0.05) 1];                % Modelo sinusoidal conservado del cono original.
% Dmodel = [1 -2 1];                    % Alternativa original; no reemplaza el modelo lateral activo.
[Ax,Bx,Cx] = am4obs(Am,Bm,Cm,Dmodel);       % Matrices aumentadas del observador sinusoidal.
Dmodelz = [1 -2 1];                        % Modelo original de doble integracion para el eje vertical.
[Az,Bz,Cz] = am4obs(Am,Bm,Cm,Dmodelz);     % Matrices aumentadas del observador vertical.

%% 14. Ganancias originales - Se calculan una vez y no se sobrescriben
[K1,Px,Ex] = dlqr(Am,Bm,Qc_ref,Rc_ref);    % Realimentacion original LQR de la planta nominal.
[K1ob,Pob,Eob] = dlqr(Ax',Cx',Qob_ref,Rob_ref);    % Diseno original del observador mediante dualidad.
Kob = K1ob';                               % Ganancia original del observador sinusoidal.
[Kz,Pz,Ez] = dlqr(Am,Bm,Qc_ref,Rc_ref);    % Llamada vertical original; coincide con K1.
[Kzob,Poz,Eoz] = dlqr(Az',Cz',Qob_ref,Rob_ref);    % Diseno original del observador vertical.
Kob2 = Kzob';                              % Ganancia original del observador vertical.
K_ref = K1;                                % Copia protegida para el caso azul y la busqueda.
Kob_ref = Kob;                             % Copia protegida de la ganancia sinusoidal original.
Kob2_ref = Kob2;                           % Copia protegida de la ganancia vertical original.

%% 15. Caso original - prueba=0, estimacion inicial cero y ganancias originales
prueba_original = 0;                        % Identificador del caso azul; no apaga el observador.
xhat_ini_original = [];                     % Vacio: simu4disc inicia sus veinte estados estimados en cero.
[S_original,Y_original,U_original,X_original,Y_medida_original] = medir_sintonia( ...    % Simula y evalua el caso azul completo.
    Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_ref,Kob_ref,Kob2_ref, ...    % Planta y ganancias originales.
    r,dis,xhat_ini_original,Ts,m,g);         % Misma referencia, perturbacion y planta fisica en cero.

%% 15a. Validacion del caso original
if solo_validacion_nominal
    config.trayectoria = 'cono';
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
    metricas_robustez = guardar_validacion_nominal(config,ensayo,carpeta_resultados);
    ensayos_robustez = ensayo;

    % Ensayos de masa e inercia del cono. Se altera solo la planta fisica.
    nombres = {'masa_070','inercia_085'};
    for caso = 1:size(parametros_robustez,1)
        m_p = parametros_robustez(caso,1);
        I_p = parametros_robustez(caso,2:4);
        [sys_p,dis_p] = planta_variada(sysc,Ts,[kx ky kz],m_p,I_p,m,g,dis);
        [S_p,~,U_p,X_p,Y_p] = medir_sintonia( ...
            sys_p.A,sys_p.B,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_ref,Kob_ref,Kob2_ref, ...
            r,dis_p,xhat_ini_original,Ts,m,g);
        ensayo_p = struct('nombre',nombres{caso},'m',m_p,'inercia',I_p, ...
            'A',sys_p.A,'B',sys_p.B,'C',Cm,'dis',dis_p, ...
            'X',X_p,'Y',Y_p,'U',U_p,'S',S_p);
        metricas_robustez(caso+1,1) = guardar_validacion_nominal(config,ensayo_p,carpeta_resultados);
        ensayos_robustez(caso+1) = ensayo_p;
    end

    writetable(struct2table(metricas_robustez(:)), ...
        fullfile(carpeta_resultados,'cono_robustez_resumen.csv'));
    graficar_validacion(config,ensayo);
    graficar_robustez_cono(config,ensayos_robustez);
    if comparar_compensacion_DOB
        comparar_escenarios_DOB(config,ensayo,@medir_sintonia,carpeta_resultados,ensayos_robustez);
    end
    return
end

%% 16. Caso modificado - prueba=1, inicializacion para el cono de radio creciente
prueba_modificada = 1;                      % Caso negro: se calcula junto con el caso original azul.
xhat_ini_modificado = [];                   % Reserva del vector de inicializacion aumentada.
if prueba_modificada ~= 0                   % Activa la inicializacion modificada para el cono.
    lambda = exp(1i*0.05);                 % Frecuencia de las referencias originales [rad/muestra].
    Msen = [lambda*eye(x_size)-Am, -Bm; ...    % Ecuaciones discretas de las componentes sinusoidales.
            Cm, zeros(y_size,u_size)];     % Condiciones de salida de la referencia horizontal.
    Mcte = [eye(x_size)-Am, -Bm; ...        % Ecuaciones discretas de las componentes rampa y constante.
            Cm, zeros(y_size,u_size)];     % Condiciones de salida de altura y yaw.
    sol_sen1 = Msen \ [zeros(x_size,1); ...    % Parte que multiplica k*lambda^k en estado y entrada.
                       -1i*0.005;0.005;0;0];    % Coeficientes originales del radio creciente en x e y.
    sol_sen0 = Msen \ [-lambda*sol_sen1(1:x_size); ...    % Correccion exigida por el crecimiento del radio.
                       zeros(y_size,1)];    % Su salida horizontal no agrega un radio constante.
    sol_pend = Mcte \ [zeros(x_size,1); ...    % Coeficientes de la rampa de altura.
                       0;0;0.1;0];        % Pendiente vertical original por muestra.
    sol_cte = Mcte \ [-sol_pend(1:x_size); ...    % Termino constante de la solucion de la rampa.
                      0;0;0;pi/4];        % Mantiene yaw de referencia de 45 grados.
    xr_ini = real((sol_sen1(1:x_size) ...    % Estado horizontal de referencia con amplitud creciente.
                 + sol_sen0(1:x_size))*lambda) ...    % Evalua la parte sinusoidal en k=1.
           + sol_pend(1:x_size) ...        % Agrega el estado asociado al ascenso en k=1.
           + sol_cte(1:x_size);            % Agrega la componente constante y el yaw de referencia.
    ur_ini = real((sol_sen1(x_size+1:end) ...    % Entrada horizontal de referencia con amplitud creciente.
                 + sol_sen0(x_size+1:end))*lambda) ...    % Evalua la entrada sinusoidal en k=1.
           + sol_pend(x_size+1:end) ...    % Agrega la entrada asociada a la rampa en k=1.
           + sol_cte(x_size+1:end);        % Agrega la componente constante de entrada.
    ur_ant = real(sol_sen0(x_size+1:end)) ...    % Entrada horizontal de referencia en k=0.
           + sol_cte(x_size+1:end);        % Componente constante de la entrada anterior.
    xhat_ini_modificado = [-xr_ini;-ur_ini;-ur_ant];    % Inicializacion aumentada utilizada en las pruebas del cono.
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
Kob_opt = Kob_ref;                          % Respaldo: ganancia sinusoidal original.
Kob2_opt = Kob2_ref;                        % Respaldo: ganancia vertical original.
S_opt = S_K;                               % Inicia con el resultado de la busqueda de K.
for qd = [1 3 10 30 100]                    % Recorre los pesos aumentados de perturbacion.
    Qob_c = diag([ones(1,12),qd*ones(1,8)]);    % Los primeros doce pesos permanecen en uno.
    Kob_c = dlqr(Ax',Cx',Qob_c,Rob_ref)';    % Ganancia candidata del observador sinusoidal.
    Kob2_c = dlqr(Az',Cz',Qob_c,Rob_ref)';    % Ganancia candidata del observador vertical.
    if max(abs(eig(Ax-Kob_c*Cx))) >= 1 || ...    % Estabilidad nominal del observador sinusoidal.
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
        Kob_opt = Kob_c;                    % Guarda la ganancia sinusoidal seleccionada.
        Kob2_opt = Kob2_c;                  % Guarda la ganancia vertical seleccionada.
        S_opt = S_c;                        % Guarda las metricas del candidato admitido.
    end
end

%% 20. Resultado negro - Ganancias automaticas y arranque modificado
[S_modificado,Y_modificado,U_modificado] = medir_sintonia( ...    % Simulacion definitiva del caso negro.
    Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz,K_opt,Kob_opt,Kob2_opt, ...    % Ganancias realmente seleccionadas por la busqueda.
    r,dis,xhat_ini_modificado,Ts,m,g);       % Inicializacion para el cono y misma perturbacion del caso azul.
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
plot3(r(1,:),r(2,:),r(3,:),'r','LineWidth',1);    % Rojo: trayectoria conica de referencia.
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
    parametros = parametros_robustez;      % Usa los mismos cambios fisicos del apartado 15a.
    N_sim = size(r,2);                     % Mantiene la duracion del seguimiento nominal.
    resultado_robustez.parametros = parametros;             % Guarda los parametros fisicos utilizados en cada prueba.
    resultado_robustez.Y_original = cell(1,size(parametros,1));    % Reserva las respuestas con ganancias originales.
    resultado_robustez.Y_modificado = cell(1,size(parametros,1));    % Reserva las respuestas con ganancias automaticas.
    titulos = {'A: masa reducida un 30 %','B: inercias reducidas un 15 %'};    % Casos originales recibidos.
    figure;
    for caso = 1:size(parametros,1)         % Recorre los cambios de planta sin recalcular las ganancias.
        m_p = parametros(caso,1);          % Masa de la planta ensayada.
        I_p = parametros(caso,2:4);        % Inercias ensayadas.
        [sys_p,dis_p] = planta_variada(sysc,Ts,[kx ky kz],m_p,I_p,m,g,dis);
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
function [sys_p,dis_p] = planta_variada(sysc,Ts,arrastre,m_p,I_p,m,g,dis)
    Ac_p = sysc.A;
    Bc_p = sysc.B;
    Ac_p(4:6,4:6) = -diag(arrastre)/m_p;     % Arrastre por unidad de masa.
    Bc_p(6,1) = 1/m_p;                      % Aceleracion por unidad de empuje.
    Bc_p(10:12,2:4) = diag(1./I_p);         % Aceleraciones angulares por unidad de torque.
    sys_p = c2d(ss(Ac_p,Bc_p,sysc.C,sysc.D),Ts,'zoh');
    dis_p = dis;
    dis_p(1,:) = dis_p(1,:) + (m-m_p)*g;    % Desajuste entre los empujes de equilibrio.
end

function [S,Y,U,X,Y_medida] = medir_sintonia(Am,Bm,Cm,Ax,Bx,Cx,Az,Bz,Cz, ...    % Evalua la misma simulacion del archivo recibido.
    K,Kob,Kob2,r,dis,xhat_ini,Ts,m,g,compensar)        % Recibe las ganancias y el arranque del caso que se evalua.
    if nargin < 19
        compensar = true;
    end
    N = size(r,2);                          % Numero de muestras de esta evaluacion.
    [Yxy,Uxy] = simu4disc(Am,Bm,Cm,Ax,Bx,Cx,N,K,Kob,r,dis,xhat_ini,compensar);    % Ensayo del observador sinusoidal.
    [Yz,Uz] = simu4disc(Am,Bm,Cm,Az,Bz,Cz,N,K,Kob2,r,dis,xhat_ini,compensar);    % Ensayo del observador vertical.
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

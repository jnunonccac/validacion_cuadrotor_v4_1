function comparar_escenarios_DOB(config,base,medir,carpeta,plantas_robustez)
% Compara las leyes de control con referencias y perturbaciones compartidas.
if ~strcmp(config.trayectoria,'recta')
    config = referencia_curva_suave(config);
end
config.semilla = 0;                     % Identificador de los casos deterministas.
config.ruido = [];
config.filtro_num = [];
config.filtro_den = [];

%% Perturbaciones comunes [N; N*m; N*m; N*m]
t = config.t;
N = numel(t);
amplitud = [-0.15; 0.005; -0.004; 0.002];
inicio_pulso = 4;
fin_pulso = 11;
rampa_pulso = 0.5;
pulso = max(0,min(1,(t-inicio_pulso)/rampa_pulso)) ...
       .*max(0,min(1,(fin_pulso-t)/rampa_pulso));
omega_muestra = 0.05;
fase = [0; pi/3; 2*pi/3; pi];
rampa_armonico = 1;                     % Aumenta la amplitud durante el primer segundo.
armonico = min(t/rampa_armonico,1).*sin(omega_muestra*(0:N-1)+fase);
perturbaciones = {zeros(4,N), amplitud*pulso, amplitud.*armonico};
perfiles = {'sin_perturbacion','con_pulso','con_armonico'};

% Ruido coloreado AR(1) con desviacion estandar definida por canal.
semillas = 1:20;
polo_ruido = 0.97;
sigma = [0.05; 0.0015; 0.0012; 0.0006];
ruidos = zeros(4,N,numel(semillas));
for j = 1:numel(semillas)
    flujo = RandStream('mt19937ar','Seed',semillas(j));
    blanco = randn(flujo,4,N);
    innovacion = sqrt(1-polo_ruido^2)*blanco;
    innovacion(:,1) = blanco(:,1);      % Estado inicial con la varianza estacionaria.
    ruidos(:,:,j) = sigma.*filter(1,[1 -polo_ruido],innovacion,[],2);
end
config.perturbacion_controlada = struct('amplitud',amplitud, ...
    'inicio_pulso_s',inicio_pulso,'fin_pulso_s',fin_pulso,'rampa_pulso_s',rampa_pulso, ...
    'omega_rad_muestra',omega_muestra,'fase_rad',fase,'rampa_armonico_s',rampa_armonico, ...
    'semillas',semillas,'polo_ruido',polo_ruido,'sigma_ruido',sigma,'generador','mt19937ar');

%% Ensayos deterministas y repeticiones con ruido
modos = preparar_modos(config,base,omega_muestra);
casos = cell(numel(modos),numel(perfiles));
metricas_deterministas = cell(numel(modos),1);
metricas_por_semilla = cell(numel(modos),1);
fprintf('\n%s | comparacion controlada | %d semillas compartidas\n', ...
    config.trayectoria,numel(semillas));
for i = 1:numel(modos)
    modo = modos(i);
    for j = 1:numel(perfiles)
        [casos{i,j},metricas(j)] = simular_caso(modo,base,medir,perfiles{j},perturbaciones{j}); %#ok<AGROW>
    end
    metricas_deterministas{i} = struct2table(metricas(:));
    Y0 = casos{i,1}.Y;
    p = metricas(2);
    resumen(i,1).control = modo.nombre;
    resumen(i,1).RMSE_sin_perturbacion_m = metricas(1).RMSE_espacial_m;
    resumen(i,1).RMSE_con_pulso_m = p.RMSE_espacial_m;
    resumen(i,1).RMSE_debido_al_pulso_m = rmse_desviacion(casos{i,2}.Y,Y0);
    resumen(i,1).RMSE_debido_al_armonico_m = rmse_desviacion(casos{i,3}.Y,Y0);
    resumen(i,1).IAE_con_pulso_m_s = p.IAE_espacial_m_s;
    resumen(i,1).error_max_con_pulso_m = p.error_espacial_max_m;
    resumen(i,1).roll_max_abs_deg = p.roll_max_abs_deg;
    resumen(i,1).pitch_max_abs_deg = p.pitch_max_abs_deg;
    resumen(i,1).yaw_max_abs_deg = p.yaw_max_abs_deg;
    resumen(i,1).empuje_mando_min_N = p.empuje_mando_min_N;
    resumen(i,1).empuje_mando_max_N = p.empuje_mando_max_N;
    resumen(i,1).torque_max_con_pulso_Nm = casos{i,2}.S.TauMax;
    resumen(i,1).rho_lazo_xy = p.rho_lazo_xy;
    resumen(i,1).rho_lazo_z = p.rho_lazo_z;

    estad = zeros(numel(semillas),8);
    for j = 1:numel(semillas)
        [caso,m] = simular_caso(modo,base,medir,'ruido_coloreado',ruidos(:,:,j));
        estad(j,:) = [m.RMSE_espacial_m, rmse_desviacion(caso.Y,Y0), ...
            m.IAE_espacial_m_s, m.roll_max_abs_deg, m.pitch_max_abs_deg, ...
            m.empuje_mando_min_N, m.empuje_mando_max_N, caso.S.TauMax];
    end
    metricas_por_semilla{i} = array2table([semillas(:),estad], ...
        'VariableNames',{'semilla','RMSE_m','RMSE_debido_al_ruido_m','IAE_m_s', ...
        'roll_max_abs_deg','pitch_max_abs_deg','empuje_min_N','empuje_max_N','torque_max_Nm'});
    resumen(i,1).N_semillas = numel(semillas);
    resumen(i,1).RMSE_ruido_media_m = mean(estad(:,1));
    resumen(i,1).RMSE_ruido_DE_m = std(estad(:,1));
    resumen(i,1).RMSE_debido_al_ruido_media_m = mean(estad(:,2));
    resumen(i,1).RMSE_debido_al_ruido_DE_m = std(estad(:,2));
    resumen(i,1).IAE_ruido_media_m_s = mean(estad(:,3));
    resumen(i,1).roll_ruido_max_deg = max(estad(:,4));
    resumen(i,1).pitch_ruido_max_deg = max(estad(:,5));
    resumen(i,1).empuje_ruido_min_N = min(estad(:,6));
    resumen(i,1).empuje_ruido_max_N = max(estad(:,7));
    resumen(i,1).torque_ruido_max_Nm = max(estad(:,8));
end

tabla = struct2table(resumen);
archivo = fullfile(carpeta,[config.trayectoria '_comparacion_DOB']);
writetable(tabla,[archivo '.csv']);
save([archivo '.mat'],'config','modos','perfiles','casos','ruidos', ...
    'metricas_deterministas','metricas_por_semilla','tabla');
disp(tabla(:,{'control','RMSE_debido_al_pulso_m','RMSE_debido_al_armonico_m', ...
    'RMSE_debido_al_ruido_media_m','RMSE_debido_al_ruido_DE_m'}));
fprintf('Resumen: %s.csv\n',archivo);
graficar_comparacion(config,modos,casos);
if nargin >= 5 && ~isempty(plantas_robustez)
    comparar_robustez_suave(modos(1),plantas_robustez,medir,perturbaciones{2},carpeta);
end
end

function comparar_robustez_suave(modo,plantas,medir,pulso_externo,carpeta)
    % La ley DOB y su modelo permanecen fijos. Se cambian masa e inercias de la planta.
    config = modo.config;
    for i = 1:numel(plantas)
        planta = plantas(i);
        desajuste_N = (config.m-planta.m)*config.g;
        desajuste = zeros(size(pulso_externo));
        desajuste(1,:) = desajuste_N;     % Diferencia entre los empujes de equilibrio.

        [sin_pulso,ms] = simular_caso(modo,planta,medir,'robustez_suave_sin_pulso',desajuste);
        [con_pulso,mc] = simular_caso(modo,planta,medir,'robustez_suave_con_pulso', ...
            desajuste+pulso_externo);
        mc.ensayo = planta.nombre;
        mc.perfil_referencia = 'cono_suave';
        mc.desajuste_empuje_equilibrio_N = desajuste_N;
        mc.RMSE_sin_pulso_m = ms.RMSE_espacial_m;
        mc.RMSE_debido_al_pulso_m = rmse_desviacion(con_pulso.Y,sin_pulso.Y);
        mc.torque_mando_max_Nm = con_pulso.S.TauMax;

        resumen(i,1) = mc; %#ok<AGROW>
        casos_sin_pulso(i) = sin_pulso; %#ok<AGROW>
        casos_con_pulso(i) = con_pulso; %#ok<AGROW>
    end

    tabla = struct2table(resumen);
    archivo = fullfile(carpeta,'cono_robustez_suave');
    writetable(tabla,[archivo '.csv']);
    save([archivo '.mat'],'config','pulso_externo','casos_sin_pulso','casos_con_pulso','tabla');
    disp(tabla(:,{'ensayo','RMSE_espacial_m','RMSE_debido_al_pulso_m', ...
        'roll_max_abs_deg','pitch_max_abs_deg','empuje_mando_min_N'}));
    fprintf('Robustez del cono suave: %s.csv\n',archivo);
    graficar_robustez_cono(config,casos_con_pulso,'Cono suave con pulso - Masa e inercia');
end

function config = referencia_curva_suave(config)
    % Una vuelta con avance quintico, radio maximo 1 m y ascenso 3 m.
    t = config.t;
    q = t/t(end);
    s = 10*q.^3-15*q.^4+6*q.^5;
    theta = 2*pi*s;
    if strcmp(config.trayectoria,'cilindro')
        x = sin(theta);
        y = cos(theta)-1;               % Centro trasladado para partir del origen.
    else
        x = s.*sin(theta);
        y = s.*cos(theta);
    end
    config.r = [x; y; 3*s; zeros(size(t))];
    config.curva_suave = struct('vueltas',1,'radio_max_m',1,'altura_m',3, ...
        'duracion_s',t(end),'yaw_rad',0,'avance','quintico');
end

function modos = preparar_modos(config,base,omega_muestra)
    if strcmp(config.trayectoria,'cono_D0')
        armonico = config;
        D = [1 -2*cos(omega_muestra) 1];
        [A,B,C] = am4obs(base.A,base.B,base.C,D);
        L = dlqr(A',C',config.Qob,config.Rob)';
        armonico.observador_xy = struct('A',A,'B',B,'C',C,'D',D,'L',L);
        modos = struct('nombre',{'DOB_armonico_xy','DOB_D0_xy'}, ...
            'compensar',{true,true},'config',{armonico,config});
    else
        lqr = config;
        n = size(base.A,1);
        % Mismas salidas y pesos para los estados fisicos, con un observador de 12 estados.
        L = dlqr(base.A',base.C',config.Qob(1:n,1:n),config.Rob)';
        lqr.observador_xy = struct('A',base.A,'B',base.B,'C',base.C,'D',[],'L',L);
        lqr.observador_z = lqr.observador_xy;
        lqr.xhat0_xy = zeros(n,1);
        lqr.xhat0_z = zeros(n,1);
        lqr.Qob = config.Qob(1:n,1:n);
        modos = struct('nombre',{'con_compensacion_DOB','sin_compensacion_DOB','LQR_observador_12'}, ...
            'compensar',{true,false,false},'config',{config,config,lqr});
    end
end

function [caso,metricas] = simular_caso(modo,base,medir,perfil,perturbacion)
    c = modo.config;
    xy = c.observador_xy;
    z = c.observador_z;
    caso = base;
    caso.nombre = [perfil '_' modo.nombre];
    caso.compensar_DOB = modo.compensar;
    caso.dis = perturbacion;
    [caso.S,~,caso.U,caso.X,caso.Y] = medir(base.A,base.B,base.C, ...
        xy.A,xy.B,xy.C,z.A,z.B,z.C,c.K,xy.L,z.L,c.r,caso.dis, ...
        c.xhat0_xy,c.Ts,c.m,c.g,modo.compensar);
    [metricas,caso] = metricas_validacion(c,caso);
end

function valor = rmse_desviacion(Y,Y0)
    valor = sqrt(mean(sum((Y(1:3,:)-Y0(1:3,:)).^2,1)));
end

function graficar_comparacion(config,modos,casos)
    figure('Name',[config.trayectoria ' - Comparacion de control'], ...
        'NumberTitle','off','Color','w','Visible','on');
    estilos = {'b','k--','m-.'};
    etiquetas = strrep({modos.nombre},'_',' ');
    titulos = {'Error de seguimiento','Desviacion causada por el pulso', ...
        'Mayor magnitud entre roll y pitch','Empuje total de mando','Mayor torque de mando'};
    unidades = {'Error (m)','Desviacion (m)','Angulo (deg)','Empuje (N)','Torque (N m)'};

    ax = subplot(2,3,1);
    r = config.r;
    plot3(ax,r(1,:),r(2,:),r(3,:),'r:','LineWidth',1.5);
    hold(ax,'on');
    for i = 1:numel(modos)
        Y = casos{i,2}.Y;
        plot3(ax,Y(1,:),Y(2,:),Y(3,:),estilos{i},'LineWidth',1);
    end
    xlabel(ax,'x (m)');
    ylabel(ax,'y (m)');
    zlabel(ax,'z (m)');
    grid(ax,'on');
    view(ax,3);
    title(ax,'Trayectoria con el pulso');
    legend(ax,[{'Referencia'},etiquetas],'Location','best');

    for i = 1:numel(modos)
        pulso = casos{i,2};
        dY = pulso.Y(1:3,:)-casos{i,1}.Y(1:3,:);
        datos = [sqrt(sum(pulso.error_xyz_m.^2,1)); sqrt(sum(dY.^2,1)); ...
            max(abs(pulso.angulos_deg(1:2,:)),[],1); ...
            pulso.empuje_mando_N; max(abs(pulso.U(2:4,:)),[],1)];
        for j = 1:numel(titulos)
            ax = subplot(2,3,j+1);
            hold(ax,'on');
            plot(ax,config.t,datos(j,:),estilos{i},'LineWidth',1);
            if i == numel(modos)
                grid(ax,'on');
                xlabel(ax,'Tiempo (s)');
                ylabel(ax,unidades{j});
                title(ax,titulos{j});
                legend(ax,etiquetas,'Location','best');
            end
        end
    end
    drawnow;
end

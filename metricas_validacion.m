function [metricas,ensayo] = metricas_validacion(config,ensayo)
% Calcula las metricas y anota las series derivadas del ensayo.
if ~isfield(ensayo,'compensar_DOB')
    ensayo.compensar_DOB = true;        % Ley utilizada en las corridas originales.
end
N = size(config.r,2);
nu = size(ensayo.B,2);
assert(isequal(size(ensayo.dis),[nu N]), ...
    'La perturbacion debe tener una fila por entrada y una columna por muestra.');
assert(all(isfinite([ensayo.X(:);ensayo.Y(:);ensayo.U(:);ensayo.dis(:)])), ...
    'La simulacion contiene valores no finitos. Revise el ensayo %s.',ensayo.nombre);

% Las salidas reunidas de las dos simulaciones deben corresponder al mando reunido.
Y_reconstruida = ensayo.C*ensayo.X;
diferencia = max(abs(Y_reconstruida-ensayo.Y),[],2);
escala = max(1,max(abs(ensayo.Y),[],2));
assert(all(diferencia <= 1e-8*escala), ...
    'El estado reconstruido y las salidas difieren en el ensayo %s.',ensayo.nombre);

ensayo.error_xyz_m = ensayo.Y(1:3,:)-config.r(1:3,:);
ensayo.angulos_deg = (180/pi)*ensayo.X(7:9,:);      % Roll, pitch y yaw del modelo lineal.
error_yaw = ensayo.Y(4,:)-config.r(4,:);
ensayo.error_yaw_deg = (180/pi)*atan2(sin(error_yaw),cos(error_yaw));
ensayo.empuje_mando_N = config.m*config.g+ensayo.U(1,:);
ensayo.empuje_aplicado_N = ensayo.m*config.g+ensayo.U(1,:)+ensayo.dis(1,:);

error_espacial = sqrt(sum(ensayo.error_xyz_m.^2,1));
rmse_xyz = sqrt(mean(ensayo.error_xyz_m.^2,2));
[picos_angulos,indices_angulos] = max(abs(ensayo.angulos_deg),[],2);
picos_torques = max(abs(ensayo.U(2:4,:)),[],2);

metricas.trayectoria = config.trayectoria;
metricas.ensayo = ensayo.nombre;
metricas.prueba = config.prueba;
metricas.compensar_DOB = ensayo.compensar_DOB;
metricas.semilla = config.semilla;
metricas.N = N;
metricas.Ts_s = config.Ts;
metricas.masa_kg = ensayo.m;
metricas.Ix_kg_m2 = ensayo.inercia(1);
metricas.Iy_kg_m2 = ensayo.inercia(2);
metricas.Iz_kg_m2 = ensayo.inercia(3);
metricas.RMSE_x_m = rmse_xyz(1);
metricas.RMSE_y_m = rmse_xyz(2);
metricas.RMSE_z_m = rmse_xyz(3);
metricas.RMSE_espacial_m = sqrt(mean(error_espacial.^2));
metricas.RMSE_inicial_m = ensayo.S.Einicio;
metricas.RMSE_desde_8s_m = ensayo.S.Eposterior;
metricas.error_espacial_max_m = max(error_espacial);
metricas.IAE_espacial_m_s = config.Ts*sum(error_espacial);
metricas.roll_max_abs_deg = picos_angulos(1);
metricas.t_roll_max_s = config.t(indices_angulos(1));
metricas.pitch_max_abs_deg = picos_angulos(2);
metricas.t_pitch_max_s = config.t(indices_angulos(2));
metricas.yaw_max_abs_deg = picos_angulos(3);
metricas.RMSE_yaw_deg = sqrt(mean(ensayo.error_yaw_deg.^2));
metricas.torque_x_max_abs_Nm = picos_torques(1);
metricas.torque_y_max_abs_Nm = picos_torques(2);
metricas.torque_z_max_abs_Nm = picos_torques(3);
metricas.empuje_mando_min_N = min(ensayo.empuje_mando_N);
metricas.empuje_mando_max_N = max(ensayo.empuje_mando_N);
metricas.empuje_aplicado_min_N = min(ensayo.empuje_aplicado_N);
metricas.empuje_aplicado_max_N = max(ensayo.empuje_aplicado_N);
metricas.rho_lazo_xy = radio_lazo(ensayo,config.K,config.observador_xy);
metricas.rho_lazo_z = radio_lazo(ensayo,config.K,config.observador_z);
metricas.diferencia_salida_reconstruida_max = max(diferencia);

end

function rho = radio_lazo(planta,K,obs)
% Dinamica autonoma de [x; xhat] para el observador de esta simulacion.
[nx,nu] = size(planta.B);
F = [K zeros(nu,size(obs.A,1)-nx)];
if planta.compensar_DOB
    F(:,nx+(1:nu)) = eye(nu);
end
A_lazo = [planta.A,         -planta.B*F; ...
          obs.L*planta.C,   obs.A-obs.B*F-obs.L*obs.C];
rho = max(abs(eig(A_lazo)));
end

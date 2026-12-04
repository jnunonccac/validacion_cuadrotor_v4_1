function metricas = guardar_validacion_nominal(config,ensayo,carpeta)
% Guarda los datos completos del ensayo y una fila con las metricas.
[metricas,ensayo] = metricas_validacion(config,ensayo);
N = size(config.r,2);

if ~isfolder(carpeta)
    mkdir(carpeta);
end
nombre = sprintf('%s_%s_N%d_semilla%d',config.trayectoria,ensayo.nombre,N,config.semilla);
base = fullfile(carpeta,nombre);
save([base '.mat'],'config','ensayo','metricas');
writetable(struct2table(metricas,'AsArray',true),[base '.csv']);
fprintf('\n%s | %s | prueba=%d | N=%d | semilla=%d\n', ...
    config.trayectoria,ensayo.nombre,config.prueba,N,config.semilla);
fprintf('RMSE espacial: %.4g m\n',metricas.RMSE_espacial_m);
fprintf('Resultados: %s\n',carpeta);
fprintf('Empuje del mando: [%.4g, %.4g] N | radios de los lazos: %.8f y %.8f\n', ...
    metricas.empuje_mando_min_N,metricas.empuje_mando_max_N, ...
    metricas.rho_lazo_xy,metricas.rho_lazo_z);
end

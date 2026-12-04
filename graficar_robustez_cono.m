function graficar_robustez_cono(config,ensayos,nombre_figura)
% Figuras de sensibilidad parametrica sobre la referencia del cono.
if nargin < 3
    nombre_figura = 'Cono original - Masa e inercia';
end
figure('Name',nombre_figura, ...
    'NumberTitle','off','Color','w','Visible','on');
estilos = {'b','k--','m-.'};
etiquetas = {'Nominal','Masa al 70 %','Inercias al 85 %'};
titulos = {'Error en x','Error en y','Error en z','Mayor magnitud entre roll y pitch', ...
    'Empuje total de mando','Mayor torque de mando'};
unidades = {'Error (m)','Error (m)','Error (m)','Angulo (deg)','Empuje (N)','Torque (N m)'};
for i = 1:numel(ensayos)
    e = ensayos(i);
    datos = [e.Y(1:3,:)-config.r(1:3,:); (180/pi)*max(abs(e.X(7:8,:)),[],1); ...
        config.m*config.g+e.U(1,:); max(abs(e.U(2:4,:)),[],1)];
    for j = 1:numel(titulos)
        ax = subplot(2,3,j);
        hold(ax,'on');
        plot(ax,config.t,datos(j,:),estilos{i},'LineWidth',1);
        if i == numel(ensayos)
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

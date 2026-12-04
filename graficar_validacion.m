function graficar_validacion(config,ensayo,config_suave,ensayo_suave)
% Presenta la referencia y la respuesta XYZ registradas en cada ensayo.
figure('Name',['Validacion - ' config.trayectoria], ...
    'NumberTitle','off','Visible','on','Color','w');
if nargin == 4
    ax = subplot(2,2,1);
    dibujar_trayectoria(ax,config,ensayo,'Replica original','b');
    ax = subplot(2,2,2);
    dibujar_trayectoria(ax,config_suave,ensayo_suave,'Arranque suave','k');
    ax = subplot(2,2,[3 4]);
    error_original = sqrt(sum((ensayo.Y(1:3,:)-config.r(1:3,:)).^2,1));
    error_suave = sqrt(sum((ensayo_suave.Y(1:3,:)-config_suave.r(1:3,:)).^2,1));
    plot(ax,config.t,error_original,'b',config_suave.t,error_suave,'k','LineWidth',1);
    grid(ax,'on');
    xlabel(ax,'Tiempo (s)');
    ylabel(ax,'Error de posicion (m)');
    title(ax,'Error respecto a la referencia de cada ensayo');
    legend(ax,{'Replica original','Arranque suave'},'Location','best');
else
    ax = gca;
    dibujar_trayectoria(ax,config,ensayo,'Replica original','b');
end
drawnow;
end

function dibujar_trayectoria(ax,config,ensayo,titulo,color_respuesta)
r = config.r;
Y = ensayo.Y;
plot3(ax,r(1,:),r(2,:),r(3,:),'r--','LineWidth',1.5);
hold(ax,'on');
plot3(ax,Y(1,:),Y(2,:),Y(3,:),color_respuesta,'LineWidth',1);
hold(ax,'off');
grid(ax,'on');
view(ax,3);
xlabel(ax,'x (m)');
ylabel(ax,'y (m)');
zlabel(ax,'z (m)');
title(ax,titulo);
legend(ax,{'Referencia','Respuesta del cuadrotor'},'Location','best');
end

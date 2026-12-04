function tabla = validar_cono_no_lineal(ruta_mat)
%VALIDAR_CONO_NO_LINEAL Repite el ensayo de robustez del cono suave.
% Coloque este archivo en la carpeta de la v4.1 y ejecute:
%   validar_cono_no_lineal
% Tambien se acepta la ruta de cono_robustez_suave.mat como argumento.

if nargin < 1
    ruta_mat = fullfile(fileparts(mfilename('fullpath')), ...
        'resultados_validacion','cono_robustez_suave.mat');
end
datos = load(ruta_mat,'config','pulso_externo','casos_con_pulso','tabla');
c = datos.config;
pulso = datos.pulso_externo;
tabla = datos.tabla(:,{'ensayo','masa_kg','Ix_kg_m2','Iy_kg_m2','Iz_kg_m2'});

for i = 1:numel(datos.casos_con_pulso)
    planta = datos.casos_con_pulso(i);

    % Verifica la realizacion con una planta y ambos observadores en el caso lineal.
    paso_lineal = @(x,u,k) planta.A*x+planta.B*(u+planta.dis(:,k));
    [Ylin,Ulin] = simular_dob(c,planta,paso_lineal);
    dif_y = max(abs(Ylin(:)-planta.Y(:)));
    dif_u = max(abs(Ulin(:)-planta.U(:)));
    assert(dif_y <= 1e-8 && dif_u <= 1e-8, ...
        'Las salidas o el mando del lazo lineal difieren del ensayo guardado.');

    % Evalua las ecuaciones no lineales con retencion de orden cero.
    [Y4,~,~] = simular_no_lineal(c,planta,pulso,4);
    [Ynl,Unl,Xnl] = simular_no_lineal(c,planta,pulso,8);
    [Ynl0,~,~] = simular_no_lineal(c,planta,zeros(size(pulso)),8);

    empuje_mando = c.m*c.g+Unl(1,:);
    diferencia_rk = Ynl(1:3,:)-Y4(1:3,:);
    fila.RMSE_lineal_m = rmse_xyz(Ylin,c.r);
    fila.RMSE_no_lineal_m = rmse_xyz(Ynl,c.r);
    fila.RMSE_diferencia_lineal_no_lineal_m = rmse_xyz(Ylin,Ynl);
    fila.RMSE_pulso_no_lineal_m = rmse_xyz(Ynl,Ynl0);
    fila.roll_max_abs_no_lineal_deg = max(abs(Xnl(7,:)))*180/pi;
    fila.pitch_max_abs_no_lineal_deg = max(abs(Xnl(8,:)))*180/pi;
    fila.empuje_mando_min_no_lineal_N = min(empuje_mando);
    fila.empuje_aplicado_min_no_lineal_N = min(empuje_mando+pulso(1,:));
    fila.torque_mando_max_no_lineal_Nm = max(max(abs(Unl(2:4,:))));
    fila.diferencia_RK4_max_xyz_m = max(sqrt(sum(diferencia_rk.^2,1)));
    fila.rho_lazo_lineal_conjunto = radio_lazo_conjunto(c,planta);
    resultados(i,1) = fila; %#ok<AGROW>
end

tabla = [tabla struct2table(resultados)];
ruta_csv = fullfile(fileparts(ruta_mat),'cono_lineal_vs_no_lineal.csv');
writetable(tabla,ruta_csv);
disp(tabla(:,{'ensayo','RMSE_lineal_m','RMSE_no_lineal_m', ...
    'RMSE_diferencia_lineal_no_lineal_m','rho_lazo_lineal_conjunto'}));
fprintf('Tabla guardada en %s\n',ruta_csv);
end

function [Y,U,X] = simular_no_lineal(c,planta,pulso,subpasos)
    % Con la masa real en la dinamica, la diferencia de equilibrio se incluye
    % mediante el empuje nominal de mando y la gravedad de la planta.
    equilibrio = [c.m*c.g; 0; 0; 0];
    avanzar = @(x,u,k) paso_rk4(x,equilibrio+u+pulso(:,k), ...
        c.Ts/subpasos,subpasos,planta.m,planta.inercia(:),c.g,c.arrastre(:));
    [Y,U,X] = simular_dob(c,planta,avanzar);
end

function [Y,U,X] = simular_dob(c,planta,avanzar)
    xy = c.observador_xy;
    z = c.observador_z;
    x = c.x0;
    zxy = c.xhat0_xy;
    zz = c.xhat0_z;
    [nx,nu] = size(planta.B);
    nd = nx+(1:nu);
    N = size(c.r,2);
    Y = zeros(size(c.r));
    U = zeros(nu,N);
    X = zeros(nx,N);
    for k = 1:N
        y = planta.C*x;
        uxy = -c.K*zxy(1:nx)-zxy(nd);
        uz = -c.K*zz(1:nx)-zz(nd);
        u = [uz(1);uxy(2:end)];          % Empuje de z, torques del DOB lateral.
        e = y-c.r(:,k);
        zxy = xy.A*zxy+xy.B*u+xy.L*(e-xy.C*zxy);
        zz = z.A*zz+z.B*u+z.L*(e-z.C*zz);
        Y(:,k) = y;
        U(:,k) = u;
        X(:,k) = x;
        x = avanzar(x,u,k);
    end
    assert(all(isfinite(X(:))),'La simulacion produjo estados no finitos.');
end

function x = paso_rk4(x,entrada,h,subpasos,m,I,g,arrastre)
    for k = 1:subpasos
        a = dinamica(x,entrada,m,I,g,arrastre);
        b = dinamica(x+h*a/2,entrada,m,I,g,arrastre);
        c = dinamica(x+h*b/2,entrada,m,I,g,arrastre);
        d = dinamica(x+h*c,entrada,m,I,g,arrastre);
        x = x+h*(a+2*b+2*c+d)/6;
    end
end

function dx = dinamica(x,entrada,m,I,g,arrastre)
    % Ecuaciones de cuerpo rigido de Ren et al. (2024), (8)-(11).
    phi = x(7);
    theta = x(8);
    psi = x(9);
    sf = sin(phi); cf = cos(phi);
    st = sin(theta); ct = cos(theta);
    sy = sin(psi); cy = cos(psi);
    eje_empuje = [cy*st*cf+sy*sf; sy*st*cf-cy*sf; ct*cf];
    euler = [1, sf*tan(theta), cf*tan(theta); ...
             0, cf, -sf; ...
             0, sf/ct, cf/ct];
    v = x(4:6);
    w = x(10:12);
    a = (entrada(1)*eje_empuje-arrastre.*v)/m-[0;0;g];
    dw = (entrada(2:4)-cross(w,I.*w))./I;
    dx = [v; a; euler*w; dw];
end

function valor = rmse_xyz(y,r)
    error = y(1:3,:)-r(1:3,:);
    valor = sqrt(mean(sum(error.^2,1)));
end

function rho = radio_lazo_conjunto(c,planta)
    % Estado conjunto [x; zxy; zz]. El mando es -H*[zxy; zz].
    % La referencia entra por [0; -Lobs] y la perturbacion por [planta.B; 0].
    [nx,nu] = size(planta.B);
    xy = c.observador_xy;
    z = c.observador_z;
    Fxy = [c.K eye(nu) zeros(nu,size(xy.A,1)-nx-nu)];
    Fz = [c.K eye(nu) zeros(nu,size(z.A,1)-nx-nu)];
    Sz = diag([1 zeros(1,nu-1)]);
    H = [(eye(nu)-Sz)*Fxy Sz*Fz];
    Ae = blkdiag(xy.A-xy.L*xy.C,z.A-z.L*z.C);
    Bobs = [xy.B;z.B];
    Lobs = [xy.L;z.L];
    Acl = [planta.A,       -planta.B*H; ...
           Lobs*planta.C, Ae-Bobs*H];
    rho = max(abs(eig(Acl)));
end

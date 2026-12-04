function resultados = evidencia_A3_no_lineal()
%EVIDENCIA_A3_NO_LINEAL Reproduccion autonoma del contraste V4.1.
% Ejecutar: RA3 = evidencia_A3_no_lineal;
% MATLAB base. Incluye modelo, ganancias, referencias y metricas esperadas.
% Reproduce cono suave, nominal, masa al 70 % e inercias al 85 %.
% DOB nominal activo, planta y estimaciones inicialmente nulas, N=900.
% Integra la planta no lineal con RK4, cuatro y ocho subpasos por Ts=0.02 s.
% El mando, el pulso y la actualizacion del observador se mantienen por muestra.
% Incluye corridas sin pulso para el RMSE atribuible a la perturbacion.
% El modelo no lineal y sus funciones son los de validar_cono_no_lineal.m.
% No requiere cono_robustez_suave.mat ni otros archivos para ejecutarse.
% Si hay datos historicos, coteja ademas el MAT lineal y el CSV no lineal.
% Conserva los Main, sus ganancias, los MAT y CSV originales.
% Escribe unicamente archivos nuevos con los nombres indicados al final.
% Alcance: ensayo numerico del cono suave, sin dinamica ni limites de motor.

N=900;
Ts=0.02;
t=(0:N-1)*Ts;
q=t/t(end);
s=10*q.^3-15*q.^4+6*q.^5;
theta=2*pi*s;
r=[s.*sin(theta);s.*cos(theta);3*s;zeros(1,N)];
forma=max(0,min(1,(t-4)/0.5)).*max(0,min(1,(11-t)/0.5));
pulso=[-0.15;0.005;-0.004;0.002]*forma;
G=ganancias_incluidas();
[An,Bn,Cn]=modelo(0.5,[0.0075 0.0075 0.013],9.80122,Ts);
obw=aumentado(An,Bn,Cn,[1 -2*cos(0.05) 1],G.Kob_omega);
ob0=aumentado(An,Bn,Cn,[1 -2 1],G.Kob_0);
c=struct('m',0.5,'g',9.80122,'Ts',Ts,'t',t,'r',r, ...
    'arrastre',[0.25 0.25 0.25],'x0',zeros(12,1), ...
    'xhat0_xy',zeros(20,1),'xhat0_z',zeros(20,1), ...
    'K',G.K,'observador_xy',obw,'observador_z',ob0);
nombres={'nominal','masa_070','inercia_085'};
masas=[0.5 0.35 0.5];
inercias=[0.0075 0.0075 0.013;0.0075 0.0075 0.013; ...
    0.006375 0.006375 0.01105];
E=esperados_V41();
carpeta=fullfile(fileparts(mfilename('fullpath')),'resultados_validacion');
if ~isfolder(carpeta), mkdir(carpeta); end
archivo_mat=fullfile(carpeta,'cono_robustez_suave.mat');
hay_mat=isfile(archivo_mat);
if hay_mat
    historico=load(archivo_mat,'config','pulso_externo','casos_con_pulso');
    assert(max(abs(historico.pulso_externo(:)-pulso(:)))<1e-12);
    assert(max(abs(historico.config.r(:)-r(:)))<1e-12);
end
valores=zeros(3,11);
lineales=zeros(3,12);
res_lineal=zeros(3,1);
res_no_lineal=zeros(3,1);
mat_cotejado=false(3,1);
dif_mat=nan(3,3);
rmse_sin_pulso=zeros(3,1);
rmse_atribuible_pulso=zeros(3,1);
casos=cell(3,1);
trazas=cell(3,1);

for i=1:3
    [A,B,C]=modelo(masas(i),inercias(i,:),c.g,Ts);
    % La planta lineal usa su equilibrio real; se suma el desajuste nominal.
    desajuste=zeros(4,N);
    desajuste(1,:)=(c.m-masas(i))*c.g;
    planta=struct('nombre',nombres{i},'m',masas(i),'inercia',inercias(i,:), ...
        'A',A,'B',B,'C',C,'dis',pulso+desajuste);
    paso_lineal=@(x,u,k) A*x+B*(u+planta.dis(:,k));
    [Ylin,Ulin,Xlin]=simular_dob(c,planta,paso_lineal);
    paso_sin=@(x,u,k) A*x+B*(u+desajuste(:,k));
    Ylin0=simular_dob(c,planta,paso_sin);
    % En la planta no lineal el equilibrio se incorpora una sola vez:
    % empuje nominal + u + pulso; la gravedad usa la masa real.
    [Y4,U4,X4]=simular_no_lineal(c,planta,pulso,4);
    [Ynl,Unl,Xnl]=simular_no_lineal(c,planta,pulso,8);
    [Ynl0,Unl0,Xnl0]=simular_no_lineal(c,planta,zeros(4,N),8);
    empuje=c.m*c.g+Unl(1,:);
    diferencia_rk=Ynl(1:3,:)-Y4(1:3,:);
    valores(i,:)=[rmse_xyz(Ylin,r),rmse_xyz(Ynl,r), ...
        rmse_xyz(Ylin,Ynl),rmse_xyz(Ynl,Ynl0), ...
        max(abs(Xnl(7,:)))*180/pi,max(abs(Xnl(8,:)))*180/pi, ...
        min(empuje),min(empuje+pulso(1,:)), ...
        max(max(abs(Unl(2:4,:)))), ...
        max(sqrt(sum(diferencia_rk.^2,1))),radio_lazo_conjunto(c,planta)];
    error=Ylin(1:3,:)-r(1:3,:);
    espacial=sqrt(sum(error.^2,1));
    angulos=max(abs(Xlin(7:9,:)),[],2)*180/pi;
    Tlin=c.m*c.g+Ulin(1,:);
    lineales(i,:)=[sqrt(mean(error.^2,2)).', ...
        sqrt(mean(espacial.^2)),Ts*sum(espacial),max(espacial), ...
        angulos.',min(Tlin),max(Tlin),max(max(abs(Ulin(2:4,:))))];
    rmse_sin_pulso(i)=rmse_xyz(Ylin0,r);
    rmse_atribuible_pulso(i)=rmse_xyz(Ylin,Ylin0);
    res_lineal(i)=max(abs(lineales(i,:)-E.lineal(i,:)) ...
        ./max(1,abs(E.lineal(i,:))));
    % El residuo RK4 esta cerca del redondeo de maquina; se verifica una cota.
    columnas=[1:9 11];
    res_no_lineal(i)=max(abs(valores(i,columnas)-E.nl(i,columnas)) ...
        ./max(1,abs(E.nl(i,columnas))));
    assert(res_lineal(i)<1e-7,'Las metricas lineales V4.1 difieren.');
    assert(res_no_lineal(i)<1e-7,'Las metricas no lineales V4.1 difieren.');
    assert(valores(i,10)<1e-9,'Diferencia RK4 cuatro/ocho subpasos excesiva.');
    assert(valores(i,11)<1,'El lazo lineal conjunto no es Schur.');
    assert(all(isfinite([Ylin(:);Ulin(:);Xlin(:);Ynl(:);Unl(:);Xnl(:)])));
    if hay_mat
        p=historico.casos_con_pulso(i);
        assert(abs(p.m-planta.m)<1e-12);
        assert(max(abs(p.inercia(:)-planta.inercia(:)))<1e-12);
        assert(max(abs(p.dis(:)-planta.dis(:)))<1e-12);
        dif_mat(i,:)=[max(abs(Ylin(:)-p.Y(:))), ...
            max(abs(Ulin(:)-p.U(:))),max(abs(Xlin(:)-p.X(:)))];
        assert(max(dif_mat(i,:))<1e-8,'El lazo lineal difiere del MAT.');
        mat_cotejado(i)=true;
    end
    casos{i}=struct('planta',planta,'lineal',struct('Y',Ylin,'U',Ulin, ...
        'X',Xlin,'Y0',Ylin0),'no_lineal',struct('Y',Ynl,'U',Unl,'X',Xnl, ...
        'Y0',Ynl0,'U0',Unl0,'X0',Xnl0), ...
        'RK4_cuatro',struct('Y',Y4,'U',U4,'X',X4));
    diferencia=sqrt(sum((Ylin(1:3,:)-Ynl(1:3,:)).^2,1));
    trazas{i}=table(repmat(nombres(i),N,1),(1:N).',t.', ...
        r(1,:).',r(2,:).',r(3,:).', ...
        Ylin(1,:).',Ylin(2,:).',Ylin(3,:).', ...
        Ynl(1,:).',Ynl(2,:).',Ynl(3,:).',diferencia.', ...
        (Xnl(7,:)*180/pi).',(Xnl(8,:)*180/pi).', ...
        empuje.',Unl(2,:).',Unl(3,:).',Unl(4,:).', ...
        'VariableNames',{'ensayo','muestra','t_s','rx_m','ry_m','rz_m', ...
        'x_lineal_m','y_lineal_m','z_lineal_m','x_no_lineal_m', ...
        'y_no_lineal_m','z_no_lineal_m','diferencia_posicion_m', ...
        'roll_no_lineal_deg','pitch_no_lineal_deg','empuje_mando_N', ...
        'tau_x_Nm','tau_y_Nm','tau_z_Nm'});
end

cols={'RMSE_lineal_m','RMSE_no_lineal_m', ...
    'RMSE_diferencia_lineal_no_lineal_m','RMSE_pulso_no_lineal_m', ...
    'roll_max_abs_no_lineal_deg','pitch_max_abs_no_lineal_deg', ...
    'empuje_mando_min_no_lineal_N','empuje_aplicado_min_no_lineal_N', ...
    'torque_mando_max_no_lineal_Nm','diferencia_RK4_max_xyz_m', ...
    'rho_lazo_lineal_conjunto'};
tabla=[table(nombres(:),masas(:),inercias(:,1),inercias(:,2),inercias(:,3), ...
    'VariableNames',{'ensayo','masa_kg','Ix_kg_m2','Iy_kg_m2','Iz_kg_m2'}), ...
    array2table(valores,'VariableNames',cols)];
tabla.residuo_lineal_relativo_max=res_lineal;
tabla.residuo_no_lineal_relativo_max=res_no_lineal;
tabla.MAT_original_cotejado=mat_cotejado;
tabla.dif_MAT_Y_max=dif_mat(:,1);
tabla.dif_MAT_U_max=dif_mat(:,2);
tabla.dif_MAT_X_max=dif_mat(:,3);
tabla.CSV_no_lineal_cotejado=false(3,1);
tabla.residuo_CSV_no_lineal_relativo_max=nan(3,1);
archivo_csv=fullfile(carpeta,'cono_lineal_vs_no_lineal.csv');
if isfile(archivo_csv)
    T=readtable(archivo_csv);
    for i=1:3
        j=find(strcmp(T.ensayo,nombres{i}));
        assert(isscalar(j),'Falta la variante en el CSV no lineal.');
        v=T{j,cols};
        z=max(abs(valores(i,columnas)-v(columnas))./max(1,abs(v(columnas))));
        assert(z<1e-7,'El CSV no lineal no coincide.');
        tabla.CSV_no_lineal_cotejado(i)=true;
        tabla.residuo_CSV_no_lineal_relativo_max(i)=z;
    end
end
cols_lin={'RMSE_x_m','RMSE_y_m','RMSE_z_m','RMSE_espacial_m', ...
    'IAE_espacial_m_s','error_espacial_max_m','roll_max_abs_deg', ...
    'pitch_max_abs_deg','yaw_max_abs_deg','empuje_mando_min_N', ...
    'empuje_mando_max_N','torque_mando_max_Nm'};
tabla_lineal=[table(nombres(:),'VariableNames',{'ensayo'}), ...
    array2table(lineales,'VariableNames',cols_lin)];
tabla_lineal.RMSE_sin_pulso_m=rmse_sin_pulso;
tabla_lineal.RMSE_atribuible_pulso_m=rmse_atribuible_pulso;
maximo_mm=1000*max(valores(:,3));
assert(abs(maximo_mm-0.071)<0.0005001,'No coincide el redondeo de 0.071 mm.');
entorno=table({version},{version('-release')},{computer},N,Ts,4,8, ...
    {version_toolbox('control')},{version_toolbox('symbolic')}, ...
    'VariableNames',{'version_MATLAB','release_MATLAB','plataforma','N', ...
    'Ts_s','subpasos_comparacion','subpasos_reportados', ...
    'Control_System_Toolbox','Symbolic_Math_Toolbox'});
resultados=struct('resumen',tabla,'lineal',tabla_lineal, ...
    'trazas',vertcat(trazas{:}),'casos',{casos},'config',c, ...
    'pulso_externo',pulso,'ganancias',G,'entorno',entorno, ...
    'max_RMSE_lineal_no_lineal_mm',maximo_mm);
writetable(tabla,fullfile(carpeta,'verificacion_A3_no_lineal.csv'));
writetable(tabla_lineal,fullfile(carpeta,'verificacion_A3_lineal.csv'));
writetable(resultados.trazas,fullfile(carpeta,'trazas_A3_lineal_no_lineal.csv'));
writetable(entorno,fullfile(carpeta,'entorno_A3.csv'));
save(fullfile(carpeta,'verificacion_A3_no_lineal.mat'),'resultados');
fprintf('\nComprobacion autonoma A3 completada.\n');
fprintf('3 plantas; 15 corridas; 900 muestras por corrida.\n');
fprintf('Casos lineales cotejados con el MAT original: %d de 3.\n', ...
    sum(mat_cotejado));
fprintf('Filas cotejadas con el CSV no lineal: %d de 3.\n', ...
    sum(tabla.CSV_no_lineal_cotejado));
fprintf('Mayor RMSE lineal/no lineal: %.12g mm.\n',maximo_mm);
disp(tabla(:,{'ensayo','RMSE_diferencia_lineal_no_lineal_m', ...
    'diferencia_RK4_max_xyz_m','rho_lazo_lineal_conjunto'}));
fprintf('Resultados auxiliares: %s\n',carpeta);
end

function texto=version_toolbox(nombre)
v=ver(nombre);
if isempty(v), texto='No instalado'; else, texto=v(1).Version; end
end

function [A,B,C] = modelo(m,I,g,Ts)
Ac = zeros(12);
Ac(1:3,4:6) = eye(3);
Ac(4:6,4:6) = -diag([0.25 0.25 0.25])/m;
Ac(4,8) = g;
Ac(5,7) = -g;
Ac(7:9,10:12) = eye(3);
Bc = zeros(12,4);
Bc(6,1) = 1/m;
Bc(10:12,2:4) = diag(1./I);
C = zeros(4,12);
C(1,1) = 1; C(2,2) = 1; C(3,3) = 1; C(4,9) = 1;
% ZOH por exponencial de bloques; mismos modelos que los Main.
E = expm([Ac Bc;zeros(4,16)]*Ts);
A = E(1:12,1:12);
B = E(1:12,13:16);
end

function ob = aumentado(A,B,C,D,L)
ob.A = [A B zeros(12,4); ...
    zeros(4,12) -D(2)*eye(4) -D(3)*eye(4); ...
    zeros(4,12) eye(4) zeros(4)];
ob.B = [B;zeros(8,4)];
ob.C = [C zeros(4,8)];
ob.L = L;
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

function E=esperados_V41()
% CSV originales: cono_robustez_suave y cono_lineal_vs_no_lineal.
% Filas: nominal, masa_070, inercia_085. Unidades segun columnas de las tablas.
% E.lineal: XYZ, RMSE espacial, IAE, error maximo, roll/pitch/yaw,
% empujes minimo/maximo y momento maximo. E.nl sigue la variable cols.
E.lineal = [
    0.022723026554472898 0.028303834548588199 0.0037704368606316001 ...
    0.036491905678782299 0.44475982066875602 0.067322794484610093 ...
    2.3609603425850798 1.85765140041191 0.042032473846619803 ...
    4.8727492875666103 5.2032431154828203 0.0067749484056428;
    0.022740277438238001 0.0283300341587093 0.0254742158911615 ...
    0.044369434621946403 0.60695734477010799 0.14722864130726801 ...
    2.8248079923390899 2.2105317521752501 0.042032473847340199 ...
    2.3956631085271498 4.9006100000000004 0.0067104529406487997;
    0.022706636971527101 0.0282986221545144 0.0037704368606316001 ...
    0.036477658539449898 0.444727680193856 0.067198474467517297 ...
    2.35699292598418 1.8576093357599699 0.042032015442283001 ...
    4.8727492875665996 5.2032431154828203 0.0062240344509145;
];
E.nl = [
    0.036491905678773799 0.036490536470806599 6.5937947941689001e-05 ...
    0.036402456803418401 2.2824311724964299 1.82642826976779 ...
    4.8775503668056697 4.8775503668056697 0.0068179074820822003 ...
    5.1391308271167796e-12 0.98019866397857802;
    0.044369434621980099 0.044367627155321901 7.0874051539064303e-05 ...
    0.036374020251008901 2.7251172701553399 2.1590231441813401 ...
    2.3956631809753799 2.3956631809753799 0.0067600529307670996 ...
    6.3150423951369695e-12 0.98027951128681101;
    0.036477658539441397 0.036476570439961699 5.3583567496332199e-05 ...
    0.036400969671758002 2.2753400399725598 1.8254225814042599 ...
    4.8771921907357196 4.8771921907357196 0.0062546722853750996 ...
    3.6926255108285196e-12 0.98153314502917299;
];
end

function G = ganancias_incluidas()
% Ganancias completas guardadas en el caso nominal de V4.1.
G.K = [
    -1.865731525903877e-15 5.1713740051448423e-15 0.97655800374509616 ...
    -1.3133088766025773e-15 7.786881331482315e-18 1.1623287819674468 ...
    -1.4575505799359799e-14 -8.1072931147005708e-15 7.6445266974467178e-15 ...
    -1.2384082858669594e-16 -1.0320350716512004e-16 1.2526272715576483e-16;
    -9.7074255816315849e-16 -0.31724064669769175 4.0140546714637837e-14 ...
    -1.9116985369389749e-15 -0.38409171846577572 1.6248564377709343e-14 ...
    1.6565836273838042 -2.9254757682251268e-15 3.4182440417327343e-15 ...
    0.35357466448266572 -5.3139931435419684e-17 5.8262615175163189e-18;
    0.31724064669770519 -2.413969494521894e-15 -2.7812435815985871e-15 ...
    0.38409171846579071 -1.5093868495085894e-15 -1.6030961196811965e-15 ...
    6.9726929938529753e-15 1.6565836273838834 2.8941631677490859e-16 ...
    1.1795972123379241e-16 0.35357466448266678 -3.3987461746928278e-17;
    7.3238989331110425e-15 -1.6565443248986676e-15 7.8182382490150063e-15 ...
    -8.5640128475765336e-17 -1.8603862994653982e-16 2.828686221917295e-15 ...
    1.9282426876707768e-15 -8.7242403442956279e-16 0.48754143621525037 ...
    -1.1770032246432346e-16 3.7211888799792571e-17 0.50037259054471317;
];
G.Kob_0 = [
    1.2434478338331114 -9.8170837997895857e-13 -4.5594667050158866e-13 ...
    -1.2450714838490278e-13;
    -4.0665508869963043e-12 1.2434478338487056 9.5750084716432408e-13 ...
    9.5400796493722909e-14;
    1.8633063131425613e-13 -5.9671841160245087e-13 0.81740894492686067 ...
    1.5862329347760089e-13;
    25.439281644470629 -4.4113877126295628e-11 -1.9757922967901794e-11 ...
    -5.6443967379573491e-12;
    -1.8777021180942519e-10 25.439281645195948 3.9502449996551612e-11 ...
    5.7309048929839079e-12;
    6.8436568355253524e-12 -2.0595928088030697e-11 6.8094512269340619 ...
    5.7050071189552198e-12;
    3.5908459807024882e-10 -34.369193970379591 -5.5830145939447946e-11 ...
    -1.694514964067888e-11;
    34.369193968960857 -8.0176765679355645e-11 -3.2700001307801559e-11 ...
    -1.0322706189532362e-11;
    1.3655410110728054e-13 -4.7084407424610138e-13 -6.0560155734534049e-14 ...
    1.3087478113988442;
    3.8683608828972454e-09 -293.12222540955833 -4.8694378186832717e-10 ...
    -2.480988208247967e-10;
    293.12222539406588 -8.2093921326292307e-10 -3.3616101974677794e-10 ...
    -1.0356137130554112e-10;
    5.5905437775196324e-12 -1.9072954447017409e-11 -2.2732667415524469e-12 ...
    28.385607324047566;
    2.7502001625143897e-11 -7.2684846471089899e-11 17.296205170751822 ...
    2.1130567366523439e-11;
    1.9520958954209822e-10 -12.174222938565489 -2.0318769830085575e-11 ...
    -1.5935827675405624e-11;
    12.17422293777692 -3.9020815123500234e-11 -1.66529966899318e-11 ...
    -4.7505409097727837e-12;
    1.1113301961130841e-12 -3.8246443328965539e-12 -2.8290336177884038e-13 ...
    5.0887658502308639;
    2.5918960427905374e-11 -6.9802773276597628e-11 16.505206870607889 ...
    1.9831851291235391e-11;
    1.8300908246275236e-10 -11.535423143933869 -1.9286333738377576e-11 ...
    -1.4749885022837082e-11;
    11.535423143194997 -3.6734918285159331e-11 -1.5606684565361906e-11 ...
    -4.4794242063118864e-12;
    9.9701066200349008e-13 -3.4758952890462965e-12 -2.5928605515290369e-13 ...
    4.4720594027309826;
];
G.Kob_omega = [
    1.2350050579315337 -1.0329229054063267e-12 -2.0194865219410212e-13 ...
    2.9355368956377659e-14;
    -1.082821174624741e-12 1.2350050579217122 -1.29193235375444e-12 ...
    7.2014798893297658e-13;
    -1.6788198979225043e-13 -9.1207453041135777e-13 0.80122223050673957 ...
    -4.847943096853918e-14;
    25.008869589681456 -4.5106216267588294e-11 -9.2188667163709383e-12 ...
    1.0784435170332579e-12;
    -4.8430710246629222e-11 25.008869589237893 -6.0124084122374716e-11 ...
    3.2913975908599166e-11;
    -6.0049191926579503e-12 -3.3325191923542319e-11 6.2022102477020624 ...
    -1.6861567339355672e-12;
    8.9066131164630557e-11 -33.288344328804392 1.1830586987660033e-10 ...
    -6.147159998419965e-11;
    33.288344329608215 -7.5829814853275053e-11 -1.7128816597243542e-11 ...
    8.035700709718855e-13;
    5.0304063491187807e-14 6.231401525148206e-13 -6.1364268455585618e-14 ...
    1.3036833582493159;
    9.3742688201483526e-10 -275.45164878177803 1.3144770057190338e-09 ...
    -6.6476432063607387e-10;
    275.45164878986714 -7.3578928027376493e-10 -1.7797706148490438e-10 ...
    -2.1458365076264668e-12;
    3.2213298979939104e-12 2.7081430118636725e-11 -2.5959616136956261e-12 ...
    28.112529613891269;
    -2.2603202212109745e-11 -1.4289037002846368e-10 14.152959257262122 ...
    -5.9941148194649877e-12;
    4.1194321815631474e-11 -10.48167065127838 6.5941796999605775e-11 ...
    -3.3429339592375806e-11;
    10.481670651641791 -3.2465216018245914e-11 -8.1422565119575574e-12 ...
    -6.8666065918197571e-13;
    8.0437480792144079e-13 4.6453367579840137e-12 -5.5243760025800335e-13 ...
    4.9595224065492873;
    -2.1119656840574217e-11 -1.3434568245480094e-10 13.767182743790245 ...
    -5.7075696649899545e-12;
    3.9554889127137298e-11 -10.098399926373718 6.2401698643875912e-11 ...
    -3.1548594664971354e-11;
    10.098399926720401 -3.1010177162904145e-11 -7.7820052536787795e-12 ...
    -6.0585865234127225e-13;
    7.1365089137641453e-13 4.1101447786218519e-12 -4.8043906570584669e-13 ...
    4.3870129637083624;
];
end


function resultados = evidencia_new_1()
%EVIDENCIA_NEW_1 Amplia la Figura 7 del cono ORIGINAL de V4.1.
% Ejecutar: RNEW1 = evidencia_new_1;
% Modelo lineal, 900 muestras, semilla original 1 y ganancias nominales.
% DOB activo, estimacion inicial nula; prueba_original=0 identifica el caso.
% Reproduce nominal, masa al 70 % e inercias al 85 %, por separado.
% Incluye modelo, ganancias y funciones: no requiere los Main ni toolboxes.
% Si encuentra los tres MAT originales, coteja tambien sus series completas.
% No modifica los Main, sus ganancias, los MAT originales ni sus CSV.
% Las actitudes grandes se conservan como diagnostico del modelo lineal.

N = 900;
Ts = 0.02;
m_nom = 0.5;
g = 9.80122;
I_nom = [7.5e-3 7.5e-3 1.3e-2];
t = (0:N-1)*Ts;
j = 1:N;
r = [0.005*j.*sin(0.05*j);0.005*j.*cos(0.05*j); ...
    0.1*j;(pi/4)*ones(1,N)];

% Misma llamada heredada de Main3, no el generador de las pruebas suaves.
randn('seed',1);
noi = 0.1*randn(1,N);
firma = [sum(noi),sum(noi.^2),sum(j.*noi)];
firma_esperada = [ ...
    -0.82597082116123099 9.3511820860322103 -392.89292007906283];
assert(max(abs(firma-firma_esperada)) < 1e-9, ...
    'El ruido no coincide con la semilla original de V4.1.');
primeras_esperadas = [ ...
    0.097944887909532985 -0.026561126812383568 -0.054837272005714637 ...
    -0.0096267955052387003 -0.13806708657954 -0.072837103826966093 ...
    0.18860020059329299 -0.29413858928247832];
assert(max(abs(noi(1:8)-primeras_esperadas)) < 1e-12, ...
    'Las primeras muestras del ruido original no coinciden.');
externa = repmat(filter([0 0.0122 -0.0122], ...
    [1 -1.9905 0.9994],noi),4,1);

G = ganancias_incluidas();
[An,Bn,Cn] = modelo(m_nom,I_nom,g,Ts);
ob_xy = aumentado(An,Bn,Cn,[1 -2*cos(0.05) 1],G.Kob_omega);
ob_z = aumentado(An,Bn,Cn,[1 -2 1],G.Kob_0);
nombres = {'nominal','masa_070','inercia_085'};
masas = [m_nom,0.70*m_nom,m_nom];
inercias = [I_nom;I_nom;0.85*I_nom];
esperados = metricas_esperadas();
carpeta_raiz = fileparts(mfilename('fullpath'));
carpeta = fullfile(carpeta_raiz,'resultados_validacion');
if ~isfolder(carpeta)
    mkdir(carpeta);
end
casos = cell(3,1);
trazas = cell(3,1);

for ic = 1:3
    [A,B,C] = modelo(masas(ic),inercias(ic,:),g,Ts);
    dis = externa;
    desajuste_peso = (m_nom-masas(ic))*g;
    dis(1,:) = dis(1,:)+desajuste_peso;
    [Y,U,X] = simular(A,B,C,G.K,ob_xy,ob_z,r,dis);
    assert(all(isfinite([Y(:);U(:);X(:)])), ...
        'La simulacion contiene valores no finitos.');
    error_xyz = Y(1:3,:)-r(1:3,:);
    angulos_deg = (180/pi)*X(7:9,:);
    empuje_mando = m_nom*g+U(1,:);
    mayor_angulo = max(abs(angulos_deg(1:2,:)),[],1);
    mayor_torque = max(abs(U(2:4,:)),[],1);
    error_espacial = sqrt(sum(error_xyz.^2,1));
    rmse = sqrt(mean(error_xyz.^2,2));
    max_angulos = max(abs(angulos_deg),[],2);
    valores = [rmse.',sqrt(mean(error_espacial.^2)), ...
        max_angulos.',min(empuje_mando),max(empuje_mando), ...
        max(mayor_torque),Ts*sum(error_espacial),max(error_espacial)];
    residuo = max(abs(valores-esperados(ic,:)) ...
        ./max(1,abs(esperados(ic,:))));
    assert(residuo < 1e-7,'Las metricas no coinciden con V4.1: %s.',nombres{ic});
    diferencia_salida = max(max(abs(C*X-Y)));
    assert(diferencia_salida < 1e-7,'La reunion de ramas no coincide con X.');

    original = fullfile(carpeta,sprintf('cono_%s_N900_semilla1.mat',nombres{ic}));
    cotejo = cotejar_mat(original,r,dis,Y,U,X,A,B,G,ob_xy,ob_z);
    filas(ic).ensayo = nombres{ic}; %#ok<AGROW>
    filas(ic).N = N;
    filas(ic).semilla = 1;
    filas(ic).masa_kg = masas(ic);
    filas(ic).RMSE_x_m = rmse(1);
    filas(ic).RMSE_y_m = rmse(2);
    filas(ic).RMSE_z_m = rmse(3);
    filas(ic).RMSE_espacial_m = valores(4);
    filas(ic).roll_max_abs_deg = max_angulos(1);
    filas(ic).pitch_max_abs_deg = max_angulos(2);
    filas(ic).yaw_max_abs_deg = max_angulos(3);
    filas(ic).angulo_max_roll_pitch_deg = max(mayor_angulo);
    filas(ic).empuje_mando_min_N = min(empuje_mando);
    filas(ic).empuje_mando_max_N = max(empuje_mando);
    filas(ic).torque_max_abs_Nm = max(mayor_torque);
    filas(ic).IAE_espacial_m_s = Ts*sum(error_espacial);
    filas(ic).error_espacial_max_m = max(error_espacial);
    filas(ic).residuo_metricas_relativo_max = residuo;
    filas(ic).residuo_salida_max = diferencia_salida;
    filas(ic).MAT_original_disponible = cotejo.disponible;
    filas(ic).residuo_MAT_Y_max = cotejo.Y;
    filas(ic).residuo_MAT_U_max = cotejo.U;
    filas(ic).residuo_MAT_X_max = cotejo.X;

    casos{ic} = struct('nombre',nombres{ic},'m',masas(ic), ...
        'inercia',inercias(ic,:),'A',A,'B',B,'C',C,'dis',dis, ...
        'X',X,'Y',Y,'U',U,'error_xyz_m',error_xyz, ...
        'angulos_deg',angulos_deg,'empuje_mando_N',empuje_mando, ...
        'mayor_roll_pitch_deg',mayor_angulo,'mayor_torque_Nm',mayor_torque);
    trazas{ic} = table(repmat(nombres(ic),N,1),j.',t.', ...
        r(1,:).',r(2,:).',r(3,:).',r(4,:).', ...
        Y(1,:).',Y(2,:).',Y(3,:).',Y(4,:).', ...
        error_xyz(1,:).',error_xyz(2,:).',error_xyz(3,:).', ...
        angulos_deg(1,:).',angulos_deg(2,:).',angulos_deg(3,:).', ...
        mayor_angulo.',empuje_mando.',U(2,:).',U(3,:).',U(4,:).', ...
        mayor_torque.',dis(1,:).',dis(2,:).',dis(3,:).',dis(4,:).', ...
        'VariableNames',{'ensayo','muestra','t_s', ...
        'rx_m','ry_m','rz_m','rpsi_rad','x_m','y_m','z_m','psi_rad', ...
        'error_x_m','error_y_m','error_z_m','roll_deg','pitch_deg','yaw_deg', ...
        'max_roll_pitch_deg','empuje_mando_N','torque_x_Nm','torque_y_Nm', ...
        'torque_z_Nm','max_torque_Nm','entrada_dT_N', ...
        'entrada_tau_x_Nm','entrada_tau_y_Nm','entrada_tau_z_Nm'});
end

resultados.resumen = struct2table(filas);
resultados.trazas = vertcat(trazas{:});
resultados.casos = casos;
resultados.config = struct('N',N,'Ts',Ts,'t',t,'r',r,'semilla',1, ...
    'ruido',noi,'dis_externa',externa,'m_nom',m_nom,'g',g, ...
    'ganancias',G,'observador_xy',ob_xy,'observador_z',ob_z);
resultados.esperados_V41 = esperados;
assert(height(resultados.trazas) == 2700,'Cantidad incorrecta de muestras.');
writetable(resultados.resumen,fullfile(carpeta,'verificacion_new_1.csv'));
writetable(resultados.trazas,fullfile(carpeta,'trazas_new_1.csv'));
save(fullfile(carpeta,'verificacion_new_1.mat'),'resultados');
figura = dibujar(t,casos);
drawnow;
exportgraphics(figura,fullfile(carpeta,'figura7_ampliada.png'),'Resolution',600);
exportgraphics(figura,fullfile(carpeta,'figura7_ampliada.pdf'),'ContentType','vector');
resultados.figura = figura;
fprintf('\nComprobacion NEW-1 completada.\n');
fprintf('3 variantes del cono ORIGINAL; 900 muestras por variante.\n');
fprintf('Ganancias nominales, DOB activo, semilla 1 y estimaciones iniciales nulas.\n');
fprintf('MAT originales cotejados: %d de 3.\n', ...
    sum(resultados.resumen.MAT_original_disponible));
disp(resultados.resumen(:,{'ensayo','RMSE_espacial_m', ...
    'angulo_max_roll_pitch_deg','empuje_mando_min_N', ...
    'empuje_mando_max_N','torque_max_abs_Nm'}));
fprintf('Figura y evidencia: %s\n',carpeta);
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

function [Y,U,X] = simular(A,B,C,K,xy,zz,r,dis)
N = size(r,2);
[Yxy,Uxy] = rama(A,B,C,K,xy,r,dis);
[Yz,Uz] = rama(A,B,C,K,zz,r,dis);
Y = [Yxy(1:2,:);Yz(3,:);Yxy(4,:)];
U = [Uz(1,:);Uxy(2:4,:)];
X = zeros(12,N);
x = zeros(12,1);
for k = 1:N
    X(:,k) = x;
    x = A*x+B*(U(:,k)+dis(:,k));
end
end

function [Y,U] = rama(A,B,C,K,ob,r,dis)
N = size(r,2);
x = zeros(12,1);
xhat = zeros(20,1);
Y = zeros(4,N);
U = zeros(4,N);
for k = 1:N
    y = C*x;
    u = -K*xhat(1:12)-xhat(13:16);
    Y(:,k) = y;
    U(:,k) = u;
    xhat = ob.A*xhat+ob.B*u+ob.L*(y-r(:,k)-ob.C*xhat);
    x = A*x+B*(u+dis(:,k));
end
end

function v = cotejar_mat(archivo,r,dis,Y,U,X,A,B,G,xy,zz)
v = struct('disponible',isfile(archivo),'Y',NaN,'U',NaN,'X',NaN);
if ~v.disponible
    return
end
d = load(archivo,'config','ensayo');
assert(d.config.prueba == 0 && d.config.semilla == 1, ...
    'El MAT no corresponde a la replica original: %s.',archivo);
iguales(d.config.r,r,'referencia');
iguales(d.config.K,G.K,'ganancia K');
iguales(d.config.observador_xy.L,xy.L,'ganancia lateral');
iguales(d.config.observador_z.L,zz.L,'ganancia vertical');
iguales(d.config.observador_xy.A,xy.A,'modelo aumentado lateral');
iguales(d.config.observador_z.A,zz.A,'modelo aumentado vertical');
iguales(d.ensayo.A,A,'matriz A de planta');
iguales(d.ensayo.B,B,'matriz B de planta');
iguales(d.ensayo.dis,dis,'perturbacion efectiva');
v.Y = iguales(d.ensayo.Y,Y,'salidas');
v.U = iguales(d.ensayo.U,U,'mandos');
v.X = iguales(d.ensayo.X,X,'estados');
end

function residuo = iguales(a,b,nombre)
assert(isequal(size(a),size(b)),'Dimensiones distintas en %s.',nombre);
residuo = max(abs(a(:)-b(:)));
escala = max(1,max(abs(a(:))));
assert(residuo <= 1e-8*escala,'No coincide %s con V4.1.',nombre);
end

function f = dibujar(t,casos)
f = figure('Name','NEW-1 - Cono original - Masa e inercia','Color','w', ...
    'Units','centimeters','Position',[2 2 19 12.5]);
tl = tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
titulos = {'(a) Error en x','(b) Error en y','(c) Error en z', ...
    '(d) Maximo de alabeo y cabeceo', ...
    '(e) Empuje total de mando','(f) Mayor momento de mando'};
etiquetas_y = {'Error (m)','Error (m)','Error (m)', ...
    'Angulo (grados)','Empuje (N)','Momento (N m)'};
colores = [0 0 1;0 0 0;0.85 0 0.85];
estilos = {'-','--','-.'};
ax = gobjects(1,6);
leyenda = gobjects(1,3);
for ip = 1:6
    ax(ip) = nexttile(tl,ip);
    hold(ax(ip),'on');
    for ic = 1:3
        c = casos{ic};
        if ip <= 3
            dato = c.error_xyz_m(ip,:);
        elseif ip == 4
            dato = c.mayor_roll_pitch_deg;
        elseif ip == 5
            dato = c.empuje_mando_N;
        else
            dato = c.mayor_torque_Nm;
        end
        curva = plot(ax(ip),t,dato,'Color',colores(ic,:), ...
            'LineStyle',estilos{ic},'LineWidth',0.9);
        if ip == 1
            leyenda(ic) = curva;
        end
    end
    grid(ax(ip),'on');
    box(ax(ip),'on');
    xlim(ax(ip),[0 18]);
    xlabel(ax(ip),'Tiempo (s)','FontSize',8);
    ylabel(ax(ip),etiquetas_y{ip},'FontSize',8);
    title(ax(ip),titulos{ip},'FontSize',8,'FontWeight','bold');
    set(ax(ip),'FontName','Times New Roman','FontSize',8);
    % Evita incluir los botones interactivos en las figuras exportadas.
    ax(ip).Toolbar = [];
end
ylim(ax(4),[0 180]);
yline(ax(5),0,':','Color',[0.4 0.4 0.4],'HandleVisibility','off');
lg = legend(ax(1),leyenda,{'Nominal','Masa al 70 %','Inercias al 85 %'}, ...
    'Orientation','horizontal','FontSize',8,'Box','off');
lg.Layout.Tile = 'south';
end

function E = metricas_esperadas()
% Filas: nominal, masa_070, inercia_085. Datos de los MAT/CSV de V4.1.
% Columnas: RMSE XYZ/espacial, maximos roll/pitch/yaw [grados],
% empuje minimo/maximo [N], momento maximo [N*m], IAE y error maximo.
E = [
    0.034455862812935875 0.035502786248416664 0.13610556931501358 ...
    0.14481843913034209 164.03656297245223 162.80850093108444 ...
    90.91066452537558 0.87501741766576302 20.819770625620404 ...
    15.442389779966678 1.3657653291567127 0.83873143390863303;
    0.035600027383332976 0.036554971941843782 0.090917316359759165 ...
    0.10425730831660468 167.70517070298428 167.17694443437603 ...
    90.910664525375694 -0.99938214832695849 18.65863108525749 ...
    15.442389779966678 1.192953087585404 0.65216335867897868;
    0.031828277430371955 0.032762648861088602 0.13610556931501233 ...
    0.14356586085536965 164.3643919179766 163.34608853660959 ...
    96.823760146908668 0.87501741766565466 20.819770625627196 ...
    15.442389779966678 1.3113898575090008 0.83868717864774256;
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


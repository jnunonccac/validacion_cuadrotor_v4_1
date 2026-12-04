function resultados = evidencia_observacion_03()
%EVIDENCIA_OBSERVACION_03 Comprobacion autonoma de la comparacion V4.1.
% Ejecutar: evidencia_observacion_03
% MATLAB base. Todas las funciones y ganancias estan en este mismo archivo.
% Reproduce 3 configuraciones x 3 trayectorias x (3 perfiles + 20 semillas).
% Compara la implementacion y-r con su factorizacion algebraica exacta:
%   H = Aobs-L*Cobs;
%   eta(k+1) = H*eta(k)+L*r(k);
%   z(k+1) = Aobs*z(k)+Bobs*u(k)+L*(y(k)-Cobs*z(k));
%   u(k) = -F*z(k)+F*eta(k),    xhat_original = z-eta.
% La factorizacion es una comprobacion: no sustituye el controlador V4.1.
% Comprueba ganancia unitaria para referencia constante y d=0; no implica
% error nulo para cualquier referencia variable ni perturbacion externa.
% Los tres casos conservan K, planta, salidas, referencia e inicializacion.
% Solo el par DOB activo/anulado conserva tambien Aobs, L y su dimension.
% El caso de 12 estados compara configuraciones completas. Los pesos duales
% I12/I4 no igualan su ancho de banda al del observador aumentado I20/I4.
% Los datos esperados proceden de los CSV *_comparacion_DOB.csv de V4.1.
% Este auxiliar no modifica los Main ni los resultados originales.

G = ganancias_incluidas();
[Am,Bm,Cm] = modelo_nominal();
Ts = 0.02;
N = 900;
t = (0:N-1)*Ts;
q = t/t(end);
s = 10*q.^3-15*q.^4+6*q.^5;
theta = 2*pi*s;
referencias = { [14*s;14*s;14*s;zeros(1,N)], ...
    [sin(theta);cos(theta)-1;3*s;zeros(1,N)], ...
    [s.*sin(theta);s.*cos(theta);3*s;zeros(1,N)] };
trayectorias = {'recta','cilindro','cono'};
nombres = {'con_compensacion_DOB','sin_compensacion_DOB', ...
    'LQR_observador_12'};

% Mismas perturbaciones y convencion temporal que comparar_escenarios_DOB.m.
amplitud = [-0.15;0.005;-0.004;0.002];
pulso = max(0,min(1,(t-4)/0.5)).*max(0,min(1,(11-t)/0.5));
fase = [0;pi/3;2*pi/3;pi];
armonico = min(t/1,1).*sin(0.05*(0:N-1)+fase);
perfiles = {zeros(4,N), amplitud*pulso, amplitud.*armonico};
ruidos = zeros(4,N,20);
for j = 1:20
    flujo = RandStream('mt19937ar','Seed',j);
    blanco = randn(flujo,4,N);
    innovacion = sqrt(1-0.97^2)*blanco;
    innovacion(:,1) = blanco(:,1);
    ruidos(:,:,j) = [0.05;0.0015;0.0012;0.0006] ...
        .*filter(1,[1 -0.97],innovacion,[],2);
end

ob0 = observador_aumentado(Am,Bm,Cm,[1 -2 1],G.Kob_0);
obw = observador_aumentado(Am,Bm,Cm,[1 -2*cos(0.05) 1],G.Kob_omega);
ob12 = struct('A',Am,'B',Bm,'C',Cm,'L',G.Kob_12);
esperados = datos_esperados();
rmse_ruido_por_semilla = zeros(20,9);
contados = 0;

for it = 1:3
    r = referencias{it};
    if it == 1
        lateral = ob0;
    else
        lateral = obw;
    end
    for im = 1:3
        fila = (it-1)*3+im;
        alpha = double(im == 1);
        if im == 3
            xy = ob12;
            zz = ob12;
        else
            xy = lateral;
            zz = ob0;
        end
        % Aobs/L son los mismos en el par im=1/im=2; solo cambia alpha.
        [rho_xy,dc_xy,rhoH_xy] = comprobar_regimen(Am,Bm,Cm,G.K,xy,alpha);
        [rho_z,dc_z,rhoH_z] = comprobar_regimen(Am,Bm,Cm,G.K,zz,alpha);
        errorY = 0;
        errorU = 0;
        errorHat = 0;
        YY = cell(1,3);
        for ip = 1:3
            [YY{ip},~,ey,eu,eh] = comparar_formas(Am,Bm,Cm,G.K, ...
                xy,zz,alpha,r,perfiles{ip});
            errorY = max(errorY,ey);
            errorU = max(errorU,eu);
            errorHat = max(errorHat,eh);
            contados = contados+1;
        end
        rmse_sin = rmse_posicion(YY{1},r);
        rmse_pulso = rmse_posicion(YY{2},r);
        atribuible_pulso = rmse_posicion(YY{2},YY{1});
        atribuible_armonico = rmse_posicion(YY{3},YY{1});
        for j = 1:20
            [Yn,~,ey,eu,eh] = comparar_formas(Am,Bm,Cm,G.K, ...
                xy,zz,alpha,r,ruidos(:,:,j));
            rmse_ruido_por_semilla(j,fila) = rmse_posicion(Yn,r);
            errorY = max(errorY,ey);
            errorU = max(errorU,eu);
            errorHat = max(errorHat,eh);
            contados = contados+1;
        end
        ruido_media = mean(rmse_ruido_por_semilla(:,fila));
        ruido_DE = std(rmse_ruido_por_semilla(:,fila),0);
        obtenido = [rmse_sin rmse_pulso atribuible_pulso ...
            atribuible_armonico ruido_media ruido_DE];
        error_datos = max(abs(obtenido-esperados(fila,:)));
        assert(error_datos < 1e-7, ...
            'No coincide con el CSV V4.1: %s / %s.',trayectorias{it},nombres{im});
        assert(max([errorY errorU errorHat]) < 1e-7, ...
            'Fallo de equivalencia: %s / %s.',trayectorias{it},nombres{im});

        % Identidad cuadratica: los RMSE no se suman directamente.
        e0 = YY{1}(1:3,:)-r(1:3,:);
        deltaY = YY{2}(1:3,:)-YY{1}(1:3,:);
        cruzado = 2*mean(sum(e0.*deltaY,1));
        residuo = rmse_pulso^2-rmse_sin^2-atribuible_pulso^2-cruzado;
        assert(abs(residuo) < 1e-9,'Fallo de descomposicion del error.');

        filas(fila).trayectoria = trayectorias{it}; %#ok<AGROW>
        filas(fila).configuracion = nombres{im};
        filas(fila).RMSE_sin_d_m = rmse_sin;
        filas(fila).RMSE_pulso_m = rmse_pulso;
        filas(fila).RMSE_atribuible_pulso_m = atribuible_pulso;
        filas(fila).RMSE_atribuible_armonico_m = atribuible_armonico;
        filas(fila).RMSE_ruido_media_m = ruido_media;
        filas(fila).RMSE_ruido_DE_m = ruido_DE;
        filas(fila).termino_cruzado_m2 = cruzado;
        filas(fila).residuo_identidad_m2 = abs(residuo);
        % Maximos por componente; Y contiene [m;m;m;rad] y U [N;N*m;N*m;N*m].
        filas(fila).residuo_Y_max = errorY;
        filas(fila).residuo_U_max = errorU;
        filas(fila).residuo_hat_max = errorHat;
        filas(fila).error_ganancia_DC = max(dc_xy,dc_z);
        filas(fila).rho_lazo_max = max(rho_xy,rho_z);
        filas(fila).rho_prefiltro_max = max(rhoH_xy,rhoH_z);
        filas(fila).error_vs_CSV_V41_m = error_datos;
    end
end
assert(contados == 207,'Numero de casos de cotejo incorrecto.');
resultados.resumen = struct2table(filas);
resultados.rmse_ruido_por_semilla = rmse_ruido_por_semilla;
resultados.esperados_V41 = esperados;
resultados.n_casos = contados;
resultados.ganancias = G;
resultados.Am = Am;
resultados.Bm = Bm;
resultados.Cm = Cm;
resultados.referencias = referencias;
resultados.Ts = Ts;
resultados.N = N;
carpeta = fullfile(fileparts(mfilename('fullpath')),'resultados_validacion');
if ~exist(carpeta,'dir')
    mkdir(carpeta);
end
archivo = fullfile(carpeta,'verificacion_observacion_03');
writetable(resultados.resumen,[archivo '.csv']);
save([archivo '.mat'],'resultados');
fprintf('\nComprobacion de la observacion 03 completada.\n');
fprintf('%d casos cotejados: 3 trayectorias, 3 configuraciones y 23 perfiles.\n',contados);
disp(resultados.resumen(:,{'trayectoria','configuracion','RMSE_sin_d_m', ...
    'RMSE_pulso_m','RMSE_atribuible_pulso_m','residuo_Y_max','error_ganancia_DC'}));
fprintf('Resultado: %s.csv\n',archivo);
end

function [Am,Bm,Cm] = modelo_nominal()
% Orden: [x y z vx vy vz phi theta psi p q r]'. Entrada: [dT tau_phi tau_theta tau_psi]'.
m = 0.5;
g = 9.80122;
Ac = zeros(12);
Ac(1:3,4:6) = eye(3);
Ac(4:6,4:6) = -diag([0.25 0.25 0.25])/m;
Ac(4,8) = g;
Ac(5,7) = -g;
Ac(7:9,10:12) = eye(3);
Bc = zeros(12,4);
Bc(6,1) = 1/m;
Bc(10:12,2:4) = diag(1./[7.5e-3 7.5e-3 1.3e-2]);
Cm = zeros(4,12);
Cm(1,1) = 1;
Cm(2,2) = 1;
Cm(3,3) = 1;
Cm(4,9) = 1;
% Discretizacion ZOH exacta por exponencial de bloques; no requiere c2d.
E = expm([Ac Bc;zeros(4,16)]*0.02);
Am = E(1:12,1:12);
Bm = E(1:12,13:16);
end

function o = observador_aumentado(Am,Bm,Cm,D,L)
o.A = [Am Bm zeros(12,4); ...
    zeros(4,12) -D(2)*eye(4) -D(3)*eye(4); ...
    zeros(4,12) eye(4) zeros(4)];
o.B = [Bm;zeros(8,4)];
o.C = [Cm zeros(4,8)];
o.L = L;
end

function F = ley(K,o,alpha)
F = [K zeros(4,size(o.A,1)-12)];
if alpha == 1
    assert(size(o.A,1) == 20,'Compensacion requiere el modelo aumentado.');
    F(:,13:16) = eye(4);
end
end

function [rho,errDC,rhoH] = comprobar_regimen(Am,Bm,Cm,K,o,alpha)
F = ley(K,o,alpha);
H = o.A-o.L*o.C;
M = [Am -Bm*F; o.L*Cm o.A-o.B*F-o.L*o.C];
R = [zeros(12,4);-o.L];
Cy = [Cm zeros(4,size(o.A,1))];
gananciaDC = Cy*((eye(size(M))-M)\R);
errDC = max(abs(gananciaDC(:)-reshape(eye(4),[],1)));
rho = max(abs(eig(M)));
rhoH = max(abs(eig(H)));
assert(rho < 1 && rhoH < 1,'La configuracion nominal no es estable.');
assert(errDC < 1e-8,'Ganancia DC distinta de la identidad.');
end

function [Y,U,ey,eu,eh] = comparar_formas(Am,Bm,Cm,K,xy,zz,alpha,r,dis)
[Yxy,Uxy,ey1,eu1,eh1] = simular_rama(Am,Bm,Cm,K,xy,alpha,r,dis);
[Yz,Uz,ey2,eu2,eh2] = simular_rama(Am,Bm,Cm,K,zz,alpha,r,dis);
% Misma reunion de canales que medir_sintonia en los Main originales.
Y = [Yxy(1:2,:);Yz(3,:);Yxy(4,:)];
U = [Uz(1,:);Uxy(2:4,:)];
ey = max(ey1,ey2);
eu = max(eu1,eu2);
eh = max(eh1,eh2);
end

function [Y,U,ey,eu,eh] = simular_rama(Am,Bm,Cm,K,o,alpha,r,dis)
% Dos simulaciones independientes: cada forma usa su propio estado y mando.
N = size(r,2);
na = size(o.A,1);
F = ley(K,o,alpha);
H = o.A-o.L*o.C;
x1 = zeros(12,1);
x2 = zeros(12,1);
hat1 = zeros(na,1);
z = zeros(na,1);
eta = zeros(na,1);
Y = zeros(4,N);
U = zeros(4,N);
ey = 0;
eu = 0;
eh = 0;
for k = 1:N
    y1 = Cm*x1;
    y2 = Cm*x2;
    u1 = -F*hat1;
    u2 = -F*z+F*eta;
    Y(:,k) = y1;
    U(:,k) = u1;
    ey = max(ey,max(abs(y1-y2)));
    eu = max(eu,max(abs(u1-u2)));
    eh = max(eh,max(abs(hat1-(z-eta))));
    hat1 = o.A*hat1+o.B*u1+o.L*(y1-r(:,k)-o.C*hat1);
    z = o.A*z+o.B*u2+o.L*(y2-o.C*z);
    eta = H*eta+o.L*r(:,k);
    x1 = Am*x1+Bm*(u1+dis(:,k));
    x2 = Am*x2+Bm*(u2+dis(:,k));
end
end

function valor = rmse_posicion(Y,R)
valor = sqrt(mean(sum((Y(1:3,:)-R(1:3,:)).^2,1)));
end

function E = datos_esperados()
% Filas: recta/cilindro/cono, cada una con DOB activo/anulado/LQR12.
% Columnas: RMSE sin d, con pulso, atribuible al pulso, atribuible al
% armonico, media y DE del RMSE con ruido. Todas en metros.
E = [
    0.0021224123451990002 0.0052849902611472 0.0046226737578238001 ...
    0.022814573770281101 0.0070663869947689998 0.00068172866784279999;
    0.24906897901515601 0.328950172205486 0.084587817160458295 ...
    0.026316164081001701 0.25329517052628903 0.0150159887304248;
    0.78131135341151203 2.9836530291899899 2.8314907209834401 ...
    0.39183325392298002 1.13210990980864 0.12859758390123399;
    0.0010397722369677 0.036526847080047803 0.036403116226975701 ...
    0.0179051521690929 0.012349277422585601 0.0020971167005594;
    0.053383965973150697 0.14178156165507 0.094235794165676706 ...
    0.0249246819880115 0.063403671516387095 0.013897256608367801;
    0.17945241778079701 2.85871461477443 2.8314907209834401 ...
    0.39183325392297802 0.82257724755462103 0.17393274908413101;
    0.0007769879223269 0.036491905678782299 0.036403116226975701 ...
    0.017905152169093001 0.0123902214750399 0.0020734420080855001;
    0.0533774589901913 0.14176902199646599 0.094235794165676595 ...
    0.0249246819880115 0.063414770915243099 0.013894853563828901;
    0.17279447316316701 2.8562260995824 2.8314907209834401 ...
    0.39183325392297802 0.82558280245461502 0.17198415151542101;
];
end

function G = ganancias_incluidas()
% Copia numerica de ganancias_cuadrotor.m; no requiere ese archivo externo.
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
G.Kob_12 = [
    0.71671313993603258 5.3430224931236446e-16 5.9980491917860921e-17 ...
    -3.4780471348720731e-17;
    -1.6529736072073983e-15 0.7167131399360277 -6.1033101077887572e-16 ...
    -9.6013422467310365e-16;
    -2.3631455554919598e-17 -8.4188338967264024e-16 0.63013199014665866 ...
    -2.2192727516932967e-16;
    3.2069591300904183 9.3838200853333216e-15 3.3927484883291808e-15 ...
    -1.1533873487856534e-15;
    -6.1155517354252764e-14 3.2069591300902638 -1.5896245100847392e-14 ...
    -2.6295229408028158e-14;
    -3.0387509085094751e-15 -2.890062823870244e-14 0.37171972528318908 ...
    -3.8786497071029786e-15;
    1.9952904974988477e-14 -0.8797634687613981 8.5650849045775703e-15 ...
    -2.793191830000767e-16;
    0.87976346876145306 3.8790492459499383e-15 1.7816475709205326e-15 ...
    -3.1416512432022665e-16;
    -2.4530196726099738e-16 -8.3362718434498684e-18 3.1127741087794556e-17 ...
    0.63777054222780483;
    1.6970315653491247e-14 -0.58823906944000526 1.9727066852783632e-14 ...
    -1.7603708004774521e-14;
    0.58823906944009918 7.5996676572944914e-15 1.0762918599343297e-15 ...
    9.8818937840906132e-16;
    -4.6917382671309724e-16 -7.0230270943386391e-16 1.7387630673496091e-15 ...
    0.61193808466666044;
];
end

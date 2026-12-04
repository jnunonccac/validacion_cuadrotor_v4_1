function resultados = evidencia_observacion_06()
%EVIDENCIA_OBSERVACION_06 Verificacion autonoma de los lazos lineales V4.1.
% Ejecutar: evidencia_observacion_06
% MATLAB base. No necesita otros .m, CSV, MAT ni toolboxes.
% Incluye modelo, discretizacion ZOH y ganancias nominales completas.
% Construye 29 matrices: configuraciones de Main1-Main4, variaciones del cono
% y contraparte lineal con una planta compartida y los dos observadores.
% Comprueba la matriz de estado y las entradas contra la actualizacion
% muestra a muestra, calcula TODOS los autovalores y verifica rho(M)<1.
% Incluye una comprobacion numerica cuadratica: P>0 y P-M'*P*M>0.
% Se conservan K y L al modificar masa o inercias de la planta.
% El desajuste constante de empuje es una entrada; no modifica M.
% Alcance: acotacion lineal ante entradas uniformemente acotadas.
% No demuestra seguimiento asintotico de toda referencia, reconstruccion
% exacta de perturbaciones ni estabilidad global del cuadrotor no lineal.
% No modifica los Main, sus ganancias ni las simulaciones existentes.
% Guarda un CSV resumen y un MAT con M, Nd, Nr, autovalores y P de cada caso.

format long g;
G = ganancias_incluidas();
[An,Bn,Cn] = modelo_lineal(0.5,1);
ob0 = aumentado(An,Bn,Cn,[1 -2 1],G.Kob_0);
obw = aumentado(An,Bn,Cn,[1 -2*cos(0.05) 1],G.Kob_omega);
ob12 = struct('A',An,'B',Bn,'C',Cn,'L',G.Kob_12);
trayectorias = {'recta','cilindro','cono'};
modos = {'con_compensacion_DOB','sin_compensacion_DOB','LQR_observador_12'};
ramas = {'xy','z'};
casos = {};

% Main1-Main3: tres configuraciones y dos ramas por trayectoria.
for it = 1:3
    if it == 1
        lateral = ob0;
    else
        lateral = obw;
    end
    for im = 1:3
        alpha = double(im == 1);
        if im == 3
            obs = {ob12,ob12};
        else
            obs = {lateral,ob0};
        end
        for ir = 1:2
            nombre = [trayectorias{it} '/' modos{im}];
            casos{end+1} = caso_rama(nombre,'nominal',ramas{ir}, ...
                An,Bn,Cn,G.K,obs{ir},alpha); %#ok<AGROW>
        end
    end
end

% Main4: misma compensacion; cambia el modelo lateral Domega/D0.
obs_lateral = {obw,ob0};
nombres_D = {'DOB_armonico_xy','DOB_D0_xy'};
for im = 1:2
    obs = {obs_lateral{im},ob0};
    for ir = 1:2
        casos{end+1} = caso_rama(['cono_D0/' nombres_D{im}], ...
            'nominal',ramas{ir},An,Bn,Cn,G.K,obs{ir},1); %#ok<AGROW>
    end
end

% Cono con Domega lateral y D0 vertical. Se mantiene el diseno nominal.
plantas = {'nominal','masa_070','inercias_085'};
masas = [0.5 0.35 0.5];
factores_I = [1 1 0.85];
for ip = 1:3
    [Ap,Bp,Cp] = modelo_lineal(masas(ip),factores_I(ip));
    if ip > 1
        obs = {obw,ob0};
        for ir = 1:2
            casos{end+1} = caso_rama('cono/DOB_activo',plantas{ip}, ...
                ramas{ir},Ap,Bp,Cp,G.K,obs{ir},1); %#ok<AGROW>
        end
    end
    % Realizacion de validar_cono_no_lineal.m: una planta y dos observadores.
    % Esta matriz describe solo su contraparte LINEAL, de 52 estados.
    casos{end+1} = caso_compartido(plantas{ip},Ap,Bp,Cp,G.K,obw,ob0); %#ok<AGROW>
end
assert(numel(casos) == 29,'Numero de matrices incorrecto.');

for ic = 1:numel(casos)
    c = casos{ic};
    filas(ic).caso = c.nombre; %#ok<AGROW>
    filas(ic).planta = c.planta;
    filas(ic).realizacion = c.realizacion;
    filas(ic).rama = c.rama;
    filas(ic).dimension = size(c.M,1);
    filas(ic).rho = c.rho;
    filas(ic).residuo_actualizacion = c.residuo_actualizacion;
    filas(ic).lambda_min_P = c.lambda_min_P;
    filas(ic).lambda_min_Q = c.lambda_min_Q;
    filas(ic).residuo_lyapunov = c.residuo_lyapunov;
end
detalle = struct2table(filas);
publicados = [0.980199 0.980199;0.982361 0.980280;0.983318 0.981533];
for ip = 1:3
    indices = strcmp(detalle.planta,plantas{ip});
    i_rama = indices & strcmp(detalle.realizacion,'rama');
    i_comun = indices & strcmp(detalle.realizacion,'planta_compartida');
    rho_ramas = max(detalle.rho(i_rama));
    rho_comun = max(detalle.rho(i_comun));
    assert(max(abs([rho_ramas rho_comun]-publicados(ip,:))) < 5.00001e-7, ...
        'El radio no coincide con el valor publicado: %s.',plantas{ip});
    resumen(ip).planta = plantas{ip}; %#ok<AGROW>
    resumen(ip).rho_ramas_max = rho_ramas;
    resumen(ip).rho_lineal_compartido = rho_comun;
    resumen(ip).residuo_actualizacion_max = max(detalle.residuo_actualizacion(indices));
    resumen(ip).lambda_min_P = min(detalle.lambda_min_P(indices));
    resumen(ip).lambda_min_Q = min(detalle.lambda_min_Q(indices));
    resumen(ip).residuo_lyapunov_max = max(detalle.residuo_lyapunov(indices));
end

resultados.resumen = struct2table(resumen);
resultados.detalle = detalle;
resultados.casos = casos;
resultados.ganancias = G;
resultados.n_matrices = numel(casos);
resultados.Ts = 0.02;
carpeta = fullfile(fileparts(mfilename('fullpath')),'resultados_validacion');
if ~exist(carpeta,'dir')
    mkdir(carpeta);
end
archivo = fullfile(carpeta,'verificacion_observacion_06');
writetable(resultados.resumen,[archivo '.csv']);
save([archivo '.mat'],'resultados');
fprintf('\nComprobacion de la observacion 06 completada.\n');
fprintf('29 matrices verificadas: 26 de rama y 3 de planta compartida.\n');
disp(resultados.resumen);
fprintf('CSV resumen: %s.csv\n',archivo);
fprintf('MAT con matrices, entradas, autovalores y P: %s.mat\n',archivo);
end

function [Ad,Bd,C] = modelo_lineal(m,factor_I)
% Mismo orden que los Main: [x y z vx vy vz phi theta psi p q r]'.
g = 9.80122;
I = factor_I*[7.5e-3 7.5e-3 1.3e-2];
A = zeros(12);
A(1:3,4:6) = eye(3);
A(4:6,4:6) = -diag([0.25 0.25 0.25])/m;
A(4,8) = g;
A(5,7) = -g;
A(7:9,10:12) = eye(3);
B = zeros(12,4);
B(6,1) = 1/m;
B(10:12,2:4) = diag(1./I);
C = zeros(4,12);
C(1,1) = 1;
C(2,2) = 1;
C(3,3) = 1;
C(4,9) = 1;
% ZOH exacto por exponencial de bloques; no necesita Control System Toolbox.
E = expm([A B;zeros(4,16)]*0.02);
Ad = E(1:12,1:12);
Bd = E(1:12,13:16);
end

function o = aumentado(A,B,C,D,L)
o.A = [A B zeros(12,4); ...
    zeros(4,12) -D(2)*eye(4) -D(3)*eye(4); ...
    zeros(4,12) eye(4) zeros(4)];
o.B = [B;zeros(8,4)];
o.C = [C zeros(4,8)];
o.L = L;
end

function c = caso_rama(nombre,planta,rama,Ap,Bp,Cp,K,o,alpha)
na = size(o.A,1);
F = [K zeros(4,na-12)];
if alpha == 1
    F(:,13:16) = eye(4);
end
% Ecuacion (17) del manuscrito; r entra con el signo -L.
M = [Ap -Bp*F; o.L*Cp o.A-o.B*F-o.L*o.C];
Nd = [Bp;zeros(na,4)];
Nr = [zeros(12,4);-o.L];
paso = @(xi,d,r) actualizar_rama(Ap,Bp,Cp,o,F,xi,d,r);
c = analizar(nombre,planta,'rama',rama,M,Nd,Nr,paso);
end

function siguiente = actualizar_rama(Ap,Bp,Cp,o,F,xi,d,r)
x = xi(1:12);
hat = xi(13:end);
y = Cp*x;
u = -F*hat;
siguiente = [Ap*x+Bp*(u+d); ...
    o.A*hat+o.B*u+o.L*(y-r-o.C*hat)];
end

function c = caso_compartido(planta,Ap,Bp,Cp,K,xy,zz)
F = [K eye(4) zeros(4)];
Sz = diag([1 0 0 0]);
H = [(eye(4)-Sz)*F Sz*F];
Ae = blkdiag(xy.A-xy.L*xy.C,zz.A-zz.L*zz.C);
Bobs = [xy.B;zz.B];
Lobs = [xy.L;zz.L];
M = [Ap -Bp*H;Lobs*Cp Ae-Bobs*H];
Nd = [Bp;zeros(40,4)];
Nr = [zeros(12,4);-Lobs];
paso = @(xi,d,r) actualizar_compartido(Ap,Bp,Cp,xy,zz,F,xi,d,r);
c = analizar('cono/DOB_activo',planta,'planta_compartida','xy_y_z', ...
    M,Nd,Nr,paso);
end

function siguiente = actualizar_compartido(Ap,Bp,Cp,xy,zz,F,xi,d,r)
x = xi(1:12);
hxy = xi(13:32);
hz = xi(33:52);
y = Cp*x;
uxy = -F*hxy;
uz = -F*hz;
u = [uz(1);uxy(2:4)];
siguiente = [Ap*x+Bp*(u+d); ...
    xy.A*hxy+xy.B*u+xy.L*(y-r-xy.C*hxy); ...
    zz.A*hz+zz.B*u+zz.L*(y-r-zz.C*hz)];
end

function c = analizar(nombre,planta,tipo,rama,M,Nd,Nr,paso)
n = size(M,1);
% Reconstruye cada columna aplicando la actualizacion a vectores de base.
% Asi se cotejan TODOS los coeficientes, incluidos referencia y perturbacion.
Md = zeros(n);
Ndd = zeros(n,4);
Nrd = zeros(n,4);
for j = 1:n
    xi = zeros(n,1);
    xi(j) = 1;
    Md(:,j) = paso(xi,zeros(4,1),zeros(4,1));
end
for j = 1:4
    b = zeros(4,1);
    b(j) = 1;
    Ndd(:,j) = paso(zeros(n,1),b,zeros(4,1));
    Nrd(:,j) = paso(zeros(n,1),zeros(4,1),b);
end
residuo = max(abs([M(:)-Md(:);Nd(:)-Ndd(:);Nr(:)-Nrd(:)]));
assert(residuo < 1e-9,'Matrices incompatibles con la actualizacion: %s.',nombre);
autovalores = eig(M);
rho = max(abs(autovalores));
assert(rho < 1,'Radio espectral mayor o igual que 1: %s.',nombre);

% Comprobacion numerica cuadratica para la matriz concreta, no una prueba
% de robustez sobre un intervalo de parametros. Suma de Lyapunov por duplicacion.
P = eye(n);
Z = M;
for j = 1:30
    P = P+Z'*P*Z;
    Z = Z*Z;
    if norm(Z,'fro') < 1e-14
        break
    end
end
P = (P+P')/2;
Q = P-M'*P*M;
Q = (Q+Q')/2;
minP = min(eig(P));
minQ = min(eig(Q));
resLyap = norm(Q-eye(n),2);
assert(minP > 0 && minQ > 0 && resLyap < 1e-2, ...
    'No se verifico la comprobacion cuadratica: %s.',nombre);
c = struct('nombre',nombre,'planta',planta,'realizacion',tipo,'rama',rama, ...
    'M',M,'Nd',Nd,'Nr',Nr,'autovalores',autovalores,'rho',rho, ...
    'P',P,'Q',Q,'lambda_min_P',minP,'lambda_min_Q',minQ, ...
    'residuo_lyapunov',resLyap,'residuo_actualizacion',residuo);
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

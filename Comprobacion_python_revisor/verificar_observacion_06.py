"""Comprobacion opcional de la observacion 06 de V4.1.

Ejecutar: python verificar_observacion_06.py
Requiere NumPy y SciPy. La ejecucion base usa solo este archivo.
Con --v41 RUTA se cotejan tambien los resultados MATLAB guardados.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.linalg import block_diag, expm
from scipy.optimize import linear_sum_assignment


TS = 0.02
I4 = np.eye(4)
PLANTAS = (('nominal', 0.5, 1.0), ('masa_070', 0.35, 1.0),
           ('inercias_085', 0.5, 0.85))
NOMBRES = ('Nominal', 'Masa al 70 %', 'Inercias al 85 %')
TOL_RADIOS = 1e-8
TOL_MATRICES = 1e-9
TOL_AUTOVALORES = 1e-7

# Ganancias nominales con la precision de evidencia_observacion_06.m.
# El orden de los estados es x, y, z, vx, vy, vz, phi, theta, psi, p, q, r.
# El observador aumentado agrega nu(k) y nu(k-1), de cuatro estados cada uno.
K = np.array([
    [-1.865731525903877e-15, 5.1713740051448423e-15, 0.97655800374509616,
     -1.3133088766025773e-15, 7.786881331482315e-18, 1.1623287819674468,
     -1.4575505799359799e-14, -8.1072931147005708e-15, 7.6445266974467178e-15,
     -1.2384082858669594e-16, -1.0320350716512004e-16, 1.2526272715576483e-16],
    [-9.7074255816315849e-16, -0.31724064669769175, 4.0140546714637837e-14,
     -1.9116985369389749e-15, -0.38409171846577572, 1.6248564377709343e-14,
     1.6565836273838042, -2.9254757682251268e-15, 3.4182440417327343e-15,
     0.35357466448266572, -5.3139931435419684e-17, 5.8262615175163189e-18],
    [0.31724064669770519, -2.413969494521894e-15, -2.7812435815985871e-15,
     0.38409171846579071, -1.5093868495085894e-15, -1.6030961196811965e-15,
     6.9726929938529753e-15, 1.6565836273838834, 2.8941631677490859e-16,
     1.1795972123379241e-16, 0.35357466448266678, -3.3987461746928278e-17],
    [7.3238989331110425e-15, -1.6565443248986676e-15, 7.8182382490150063e-15,
     -8.5640128475765336e-17, -1.8603862994653982e-16, 2.828686221917295e-15,
     1.9282426876707768e-15, -8.7242403442956279e-16, 0.48754143621525037,
     -1.1770032246432346e-16, 3.7211888799792571e-17, 0.50037259054471317],
])

KOB_0 = np.array([
    [1.2434478338331114, -9.8170837997895857e-13, -4.5594667050158866e-13,
     -1.2450714838490278e-13],
    [-4.0665508869963043e-12, 1.2434478338487056, 9.5750084716432408e-13,
     9.5400796493722909e-14],
    [1.8633063131425613e-13, -5.9671841160245087e-13, 0.81740894492686067,
     1.5862329347760089e-13],
    [25.439281644470629, -4.4113877126295628e-11, -1.9757922967901794e-11,
     -5.6443967379573491e-12],
    [-1.8777021180942519e-10, 25.439281645195948, 3.9502449996551612e-11,
     5.7309048929839079e-12],
    [6.8436568355253524e-12, -2.0595928088030697e-11, 6.8094512269340619,
     5.7050071189552198e-12],
    [3.5908459807024882e-10, -34.369193970379591, -5.5830145939447946e-11,
     -1.694514964067888e-11],
    [34.369193968960857, -8.0176765679355645e-11, -3.2700001307801559e-11,
     -1.0322706189532362e-11],
    [1.3655410110728054e-13, -4.7084407424610138e-13, -6.0560155734534049e-14,
     1.3087478113988442],
    [3.8683608828972454e-09, -293.12222540955833, -4.8694378186832717e-10,
     -2.480988208247967e-10],
    [293.12222539406588, -8.2093921326292307e-10, -3.3616101974677794e-10,
     -1.0356137130554112e-10],
    [5.5905437775196324e-12, -1.9072954447017409e-11, -2.2732667415524469e-12,
     28.385607324047566],
    [2.7502001625143897e-11, -7.2684846471089899e-11, 17.296205170751822,
     2.1130567366523439e-11],
    [1.9520958954209822e-10, -12.174222938565489, -2.0318769830085575e-11,
     -1.5935827675405624e-11],
    [12.17422293777692, -3.9020815123500234e-11, -1.66529966899318e-11,
     -4.7505409097727837e-12],
    [1.1113301961130841e-12, -3.8246443328965539e-12, -2.8290336177884038e-13,
     5.0887658502308639],
    [2.5918960427905374e-11, -6.9802773276597628e-11, 16.505206870607889,
     1.9831851291235391e-11],
    [1.8300908246275236e-10, -11.535423143933869, -1.9286333738377576e-11,
     -1.4749885022837082e-11],
    [11.535423143194997, -3.6734918285159331e-11, -1.5606684565361906e-11,
     -4.4794242063118864e-12],
    [9.9701066200349008e-13, -3.4758952890462965e-12, -2.5928605515290369e-13,
     4.4720594027309826],
])

KOB_OMEGA = np.array([
    [1.2350050579315337, -1.0329229054063267e-12, -2.0194865219410212e-13,
     2.9355368956377659e-14],
    [-1.082821174624741e-12, 1.2350050579217122, -1.29193235375444e-12,
     7.2014798893297658e-13],
    [-1.6788198979225043e-13, -9.1207453041135777e-13, 0.80122223050673957,
     -4.847943096853918e-14],
    [25.008869589681456, -4.5106216267588294e-11, -9.2188667163709383e-12,
     1.0784435170332579e-12],
    [-4.8430710246629222e-11, 25.008869589237893, -6.0124084122374716e-11,
     3.2913975908599166e-11],
    [-6.0049191926579503e-12, -3.3325191923542319e-11, 6.2022102477020624,
     -1.6861567339355672e-12],
    [8.9066131164630557e-11, -33.288344328804392, 1.1830586987660033e-10,
     -6.147159998419965e-11],
    [33.288344329608215, -7.5829814853275053e-11, -1.7128816597243542e-11,
     8.035700709718855e-13],
    [5.0304063491187807e-14, 6.231401525148206e-13, -6.1364268455585618e-14,
     1.3036833582493159],
    [9.3742688201483526e-10, -275.45164878177803, 1.3144770057190338e-09,
     -6.6476432063607387e-10],
    [275.45164878986714, -7.3578928027376493e-10, -1.7797706148490438e-10,
     -2.1458365076264668e-12],
    [3.2213298979939104e-12, 2.7081430118636725e-11, -2.5959616136956261e-12,
     28.112529613891269],
    [-2.2603202212109745e-11, -1.4289037002846368e-10, 14.152959257262122,
     -5.9941148194649877e-12],
    [4.1194321815631474e-11, -10.48167065127838, 6.5941796999605775e-11,
     -3.3429339592375806e-11],
    [10.481670651641791, -3.2465216018245914e-11, -8.1422565119575574e-12,
     -6.8666065918197571e-13],
    [8.0437480792144079e-13, 4.6453367579840137e-12, -5.5243760025800335e-13,
     4.9595224065492873],
    [-2.1119656840574217e-11, -1.3434568245480094e-10, 13.767182743790245,
     -5.7075696649899545e-12],
    [3.9554889127137298e-11, -10.098399926373718, 6.2401698643875912e-11,
     -3.1548594664971354e-11],
    [10.098399926720401, -3.1010177162904145e-11, -7.7820052536787795e-12,
     -6.0585865234127225e-13],
    [7.1365089137641453e-13, 4.1101447786218519e-12, -4.8043906570584669e-13,
     4.3870129637083624],
])

KOB_12 = np.array([
    [0.71671313993603258, 5.3430224931236446e-16, 5.9980491917860921e-17,
     -3.4780471348720731e-17],
    [-1.6529736072073983e-15, 0.7167131399360277, -6.1033101077887572e-16,
     -9.6013422467310365e-16],
    [-2.3631455554919598e-17, -8.4188338967264024e-16, 0.63013199014665866,
     -2.2192727516932967e-16],
    [3.2069591300904183, 9.3838200853333216e-15, 3.3927484883291808e-15,
     -1.1533873487856534e-15],
    [-6.1155517354252764e-14, 3.2069591300902638, -1.5896245100847392e-14,
     -2.6295229408028158e-14],
    [-3.0387509085094751e-15, -2.890062823870244e-14, 0.37171972528318908,
     -3.8786497071029786e-15],
    [1.9952904974988477e-14, -0.8797634687613981, 8.5650849045775703e-15,
     -2.793191830000767e-16],
    [0.87976346876145306, 3.8790492459499383e-15, 1.7816475709205326e-15,
     -3.1416512432022665e-16],
    [-2.4530196726099738e-16, -8.3362718434498684e-18, 3.1127741087794556e-17,
     0.63777054222780483],
    [1.6970315653491247e-14, -0.58823906944000526, 1.9727066852783632e-14,
     -1.7603708004774521e-14],
    [0.58823906944009918, 7.5996676572944914e-15, 1.0762918599343297e-15,
     9.8818937840906132e-16],
    [-4.6917382671309724e-16, -7.0230270943386391e-16, 1.7387630673496091e-15,
     0.61193808466666044],
])

# Radios de verificacion_observacion_06.csv. Sirven para el cotejo final.
RADIOS_MATLAB = np.array([
    [0.98019866399109, 0.980198663979123],
    [0.982360702780057, 0.980279511287174],
    [0.983318125811397, 0.981533145029183],
])


def modelo_lineal(masa, factor_inercia):
    """Construye la planta discreta de 12 estados por retencion de orden cero."""
    g = 9.80122
    inercias = factor_inercia * np.array([7.5e-3, 7.5e-3, 1.3e-2])
    a = np.zeros((12, 12))
    a[:3, 3:6] = a[6:9, 9:12] = np.eye(3)
    a[3:6, 3:6] = -(0.25 / masa) * np.eye(3)
    a[3, 7], a[4, 6] = g, -g
    b = np.zeros((12, 4))
    b[5, 0] = 1.0 / masa
    b[9:12, 1:4] = np.diag(1.0 / inercias)
    c = np.eye(12)[[0, 1, 2, 8], :]
    e = expm(TS * np.vstack((np.hstack((a, b)), np.zeros((4, 16)))))
    return e[:12, :12], e[:12, 12:], c


def aumentado(nominal, coeficiente, ganancia):
    a, b, c = nominal
    # d(z) = 1 + coeficiente*z^-1 + z^-2.
    ao = np.block([
        [a, b, np.zeros((12, 4))],
        [np.zeros((4, 12)), -coeficiente * I4, -I4],
        [np.zeros((4, 12)), I4, np.zeros((4, 4))],
    ])
    bo = np.vstack((b, np.zeros((8, 4))))
    co = np.hstack((c, np.zeros((4, 8))))
    return ao, bo, co, ganancia


def formar_matrices(planta, observadores, compensar):
    """Forma xi(k+1) = M xi(k) + Nd d(k) + Nr r(k)."""
    ap, bp, cp = planta
    n_obs = tuple(len(o[0]) for o in observadores)
    f = np.zeros((4, n_obs[0]))
    f[:, :12] = K
    if compensar:
        f[:, 12:16] = I4
    h = f
    if len(observadores) == 2:
        # La planta compartida toma el empuje vertical del segundo observador.
        sz = np.diag([1, 0, 0, 0])
        h = np.hstack(((I4 - sz) @ f, sz @ f))
    ae = block_diag(*(a - l @ c for a, _, c, l in observadores))
    be = np.vstack([o[1] for o in observadores])
    le = np.vstack([o[3] for o in observadores])
    m = np.block([[ap, -bp @ h], [le @ cp, ae - be @ h]])
    nd = np.vstack((bp, np.zeros((sum(n_obs), 4))))
    nr = np.vstack((np.zeros((12, 4)), -le))

    # Cotejo por columnas con la actualizacion explicita de planta y observadores.
    # Cada columna de la identidad representa un estado o entrada unitaria.
    n = len(m)
    base = np.eye(n + 8)
    x, d, r = base[:12], base[n:n + 4], base[n + 4:]
    estimados = np.split(base[12:n], np.cumsum(n_obs)[:-1])
    mandos = [-K @ est[:12] for est in estimados]
    if compensar:
        mandos = [u - est[12:16] for u, est in zip(mandos, estimados)]
    u = mandos[0].copy()
    if len(mandos) == 2:
        u[0] = mandos[1][0]
    y = cp @ x
    siguientes = [ap @ x + bp @ (u + d)]
    for (a, b, c, l), est in zip(observadores, estimados):
        siguientes.append(a @ est + b @ u + l @ (y - r - c @ est))
    residuo = np.max(np.abs(np.hstack((m, nd, nr)) - np.vstack(siguientes)))
    return m, nd, nr, float(residuo)


def comprobar_caso(planta, observadores, compensar):
    m, nd, nr, residuo = formar_matrices(planta, observadores, compensar)
    if residuo >= TOL_MATRICES:
        raise ValueError('La actualizacion explicita no coincide con M, Nd, Nr.')
    autovalores = np.linalg.eigvals(m)
    rho = float(np.max(np.abs(autovalores)))
    if not rho < 1:
        raise ValueError(f'La matriz no satisface la condicion de Schur: {rho}.')

    # Misma suma de Lyapunov por duplicacion que en el auxiliar MATLAB.
    identidad = np.eye(len(m))
    p, z = identidad.copy(), m.copy()
    for _ in range(30):
        p = p + z.T @ p @ z
        z = z @ z
        if np.linalg.norm(z, 'fro') < 1e-14:
            break
    p = (p + p.T) / 2
    q = p - m.T @ p @ m
    q = (q + q.T) / 2
    min_p = float(np.linalg.eigvalsh(p)[0])
    min_q = float(np.linalg.eigvalsh(q)[0])
    residuo_lyap = float(np.linalg.norm(q - identidad, 2))
    if not (min_p > 0 and min_q > 0 and residuo_lyap < 1e-2):
        raise ValueError('No se verifico la desigualdad de Lyapunov.')
    return dict(M=m, Nd=nd, Nr=nr, autovalores=autovalores, rho=rho, P=p, Q=q,
                residuo=residuo, min_p=min_p, min_q=min_q, residuo_lyap=residuo_lyap)


def calcular_casos():
    """Devuelve las 26 matrices por ramas y las tres de planta compartida."""
    nominal = modelo_lineal(0.5, 1.0)
    integral = aumentado(nominal, -2.0, KOB_0)
    armonico = aumentado(nominal, -2.0 * np.cos(0.05), KOB_OMEGA)
    obs12 = (*nominal, KOB_12)
    casos = {}
    for trayectoria in ('recta', 'cilindro', 'cono'):
        lateral = integral if trayectoria == 'recta' else armonico
        modos = (
            ('con_compensacion_DOB', (lateral, integral), True),
            ('sin_compensacion_DOB', (lateral, integral), False),
            ('LQR_observador_12', (obs12, obs12), False),
        )
        for nombre, observadores, compensar in modos:
            for rama, obs in zip(('xy', 'z'), observadores):
                clave = (f'{trayectoria}/{nombre}', 'nominal', 'rama', rama)
                casos[clave] = comprobar_caso(nominal, (obs,), compensar)
    for nombre, lateral in (('DOB_armonico_xy', armonico), ('DOB_D0_xy', integral)):
        for rama, obs in zip(('xy', 'z'), (lateral, integral)):
            clave = (f'cono_D0/{nombre}', 'nominal', 'rama', rama)
            casos[clave] = comprobar_caso(nominal, (obs,), True)
    for nombre, masa, factor_i in PLANTAS:
        planta = modelo_lineal(masa, factor_i)
        if nombre != 'nominal':
            for rama, obs in zip(('xy', 'z'), (armonico, integral)):
                clave = ('cono/DOB_activo', nombre, 'rama', rama)
                casos[clave] = comprobar_caso(planta, (obs,), True)
        clave = ('cono/DOB_activo', nombre, 'planta_compartida', 'xy_y_z')
        casos[clave] = comprobar_caso(planta, (armonico, integral), True)
    return casos


def resumen(casos):
    radios = []
    for planta, _, _ in PLANTAS:
        ramas = [v['rho'] for k, v in casos.items() if k[1:3] == (planta, 'rama')]
        conjunta = casos[('cono/DOB_activo', planta, 'planta_compartida', 'xy_y_z')]
        radios.append((max(ramas), conjunta['rho']))
    return np.array(radios)


def cotejar_v41(casos, radios, carpeta):
    """Usa los archivos MATLAB como referencias despues del calculo."""
    base = carpeta / 'resultados_validacion' / 'verificacion_observacion_06'
    mat = loadmat(base.with_suffix('.mat'), variable_names=['resultados'],
                  squeeze_me=True, struct_as_record=False)['resultados']
    with base.with_suffix('.csv').open(encoding='utf-8-sig', newline='') as archivo:
        filas = {fila['planta']: fila for fila in csv.DictReader(archivo)}
    campos = ('rho_ramas_max', 'rho_lineal_compartido')
    guardados = [[float(filas[p][c]) for c in campos] for p, _, _ in PLANTAS]
    np.testing.assert_allclose(radios, guardados, rtol=0, atol=TOL_RADIOS)
    referencia = {(c.nombre, c.planta, c.realizacion, c.rama): c for c in mat.casos}
    if referencia.keys() != casos.keys() or len(casos) != mat.n_matrices:
        raise ValueError('Los casos no coinciden con los del MAT de V4.1.')
    diferencias_matrices, diferencias_polos, diferencias_radios = [], [], []
    for clave, v in casos.items():
        c = referencia[clave]
        for campo in ('M', 'Nd', 'Nr'):
            original = getattr(c, campo)
            np.testing.assert_allclose(v[campo], original, rtol=0, atol=TOL_MATRICES,
                                       err_msg=f'{clave}: {campo}')
            diferencias_matrices.append(np.max(np.abs(v[campo] - original)))
        distancia = np.abs(v['autovalores'][:, None] - c.autovalores[None, :])
        i, j = linear_sum_assignment(distancia)
        diferencias_polos.append(float(distancia[i, j].max()))
        diferencias_radios.append(abs(v['rho'] - c.rho))
    if max(diferencias_polos) > TOL_AUTOVALORES or max(diferencias_radios) > TOL_RADIOS:
        raise ValueError('Los autovalores o radios no coinciden con el MAT de V4.1.')
    print('\nCotejo con MAT y CSV de V4.1: 29 de 29 casos.')
    print(f'Diferencia maxima en M, Nd, Nr: {max(diferencias_matrices):.3e}')
    print(f'Diferencia maxima entre autovalores: {max(diferencias_polos):.3e}')
    print(f'Diferencia maxima de radios de los 29 casos: {max(diferencias_radios):.3e}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--v41', metavar='RUTA', type=Path,
                        help='Raiz de validacion_cuadrotor_v4_1 para cotejar MAT y CSV.')
    parser.add_argument('--detalle', action='store_true',
                        help='Muestra los autovalores de cada matriz reconstruida.')
    args = parser.parse_args()
    casos = calcular_casos()
    cantidades = [sum(v['M'].shape == (n, n) for v in casos.values()) for n in (24, 32, 52)]
    if len(casos) != 29 or cantidades != [6, 20, 3]:
        raise ValueError('Numero o dimensiones de matrices inesperados.')
    radios = resumen(casos)
    np.testing.assert_allclose(radios, RADIOS_MATLAB, rtol=0, atol=TOL_RADIOS)
    print('Observacion 06 | Radios espectrales (seis decimales)')
    print(f"{'Planta':<19}{'Ramas MATLAB':>14}{'Ramas Python':>14}"
          f"{'Compart. MATLAB':>17}{'Compart. Python':>17}")
    for nombre, matlab, python in zip(NOMBRES, RADIOS_MATLAB, radios):
        print(f'{nombre:<19}{matlab[0]:>14.6f}{python[0]:>14.6f}'
              f'{matlab[1]:>17.6f}{python[1]:>17.6f}')
    print('\n29 de 29 matrices verificadas: 26 por ramas y 3 de planta compartida.')
    print('Para cada M: rho(M) < 1, P positiva y P - M.T @ P @ M positiva.')
    print(f"Diferencia maxima en los seis radios: {np.max(abs(radios - RADIOS_MATLAB)):.3e}")
    print(f"Mayor residuo de actualizacion: {max(v['residuo'] for v in casos.values()):.3e}")
    print(f"Mayor residuo de Lyapunov: {max(v['residuo_lyap'] for v in casos.values()):.3e}")
    if args.detalle:
        for clave, v in casos.items():
            print(f"\n{' | '.join(clave)} | dimension {len(v['M'])} | rho = {v['rho']:.12f}")
            print(np.array2string(v['autovalores'], precision=12))
    if args.v41 is not None:
        cotejar_v41(casos, radios, args.v41)


if __name__ == '__main__':
    main()

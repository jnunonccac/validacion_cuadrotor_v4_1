"""Reproduce el contraste lineal y no lineal del cono suave de V4.1.

Ejecutar: python verificar_A3_no_lineal.py
Requiere Python 3, NumPy y SciPy. Los datos de entrada estan incorporados.
Con --v41 RUTA, compara las series y metricas con los MAT y CSV de MATLAB.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.linalg import block_diag, expm


TS = 0.02
N = 900
MASA_NOMINAL = 0.5
GRAVEDAD = 9.80122
ARRASTRE = 0.25
PLANTAS = (
    ('nominal', MASA_NOMINAL, (0.0075, 0.0075, 0.013)),
    ('masa_070', 0.35, (0.0075, 0.0075, 0.013)),
    ('inercia_085', MASA_NOMINAL, (0.006375, 0.006375, 0.01105)),
)

# Ganancias congeladas de evidencia_A3_no_lineal.m, con su precision original.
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

CAMPOS_LINEALES = (
    'RMSE_x_m', 'RMSE_y_m', 'RMSE_z_m', 'RMSE_espacial_m', 'IAE_espacial_m_s',
    'error_espacial_max_m', 'roll_max_abs_deg', 'pitch_max_abs_deg',
    'yaw_max_abs_deg', 'empuje_mando_min_N', 'empuje_mando_max_N',
    'torque_mando_max_Nm', 'RMSE_sin_pulso_m', 'RMSE_atribuible_pulso_m',
)
CAMPOS_NO_LINEALES = (
    'RMSE_lineal_m', 'RMSE_no_lineal_m', 'RMSE_diferencia_lineal_no_lineal_m',
    'RMSE_pulso_no_lineal_m', 'roll_max_abs_no_lineal_deg',
    'pitch_max_abs_no_lineal_deg', 'empuje_mando_min_no_lineal_N',
    'empuje_aplicado_min_no_lineal_N', 'torque_mando_max_no_lineal_Nm',
    'diferencia_RK4_max_xyz_m', 'rho_lazo_lineal_conjunto',
)
# Resultados MATLAB de las tres plantas. Se usan solo para cotejar las salidas.
MATLAB_LINEAL = np.array([
    [0.0227230265544722, 0.0283038345485777, 0.00377043686063173,
     0.0364919056787737, 0.444759820668639, 0.0673227944845944,
     2.36096034258484, 1.85765140041203, 0.04203247384648,
     4.87274928756661, 5.20324311548282, 0.00677494840564489,
     0.000776987922327062, 0.0364031162269704],
    [0.0227402774382413, 0.0283300341587592, 0.0254742158911612,
     0.0443694346219798, 0.606957344770713, 0.147228641307268,
     2.82480799233836, 2.21053175217517, 0.042032473848106,
     2.39566310852716, 4.90061, 0.00671045294065113,
     0.0251986615472919, 0.0363745793853076],
    [0.0227066369715263, 0.0282986221545039, 0.00377043686063169,
     0.0364776585394413, 0.444727680193738, 0.0671984744675016,
     2.3569929259844, 1.85760933576003, 0.0420320154421434,
     4.87274928756661, 5.20324311548282, 0.00622403445091159,
     0.000702178075474849, 0.0364015284411163],
])

MATLAB_NO_LINEAL = np.array([
    [0.0364919056787737, 0.0364905364708064, 6.59379479415767e-05,
     0.0364024568034181, 2.28243117249567, 1.82642826976773,
     4.87755036680568, 4.87755036680568, 0.00681790748208046,
     5.1390096384976e-12, 0.980198663979123],
    [0.0443694346219798, 0.0443676271553217, 7.0874051539177e-05,
     0.0363740202510088, 2.7251172701549, 2.15902314418129,
     2.39566318097538, 2.39566318097538, 0.00676005293077301,
     6.31507276300884e-12, 0.980279511287174],
    [0.0364776585394413, 0.0364765704399615, 5.35835674964664e-05,
     0.0364009696717578, 2.27534003997162, 1.82542258140421,
     4.87719219073573, 4.87719219073573, 0.00625467228537469,
     3.69269098658931e-12, 0.981533145029186],
])


def entradas():
    t = TS * np.arange(N)
    q = t / t[-1]
    s = 10 * q**3 - 15 * q**4 + 6 * q**5
    fase = 2 * np.pi * s
    referencia = np.vstack((s * np.sin(fase), s * np.cos(fase), 3 * s, np.zeros(N)))
    forma = np.clip((t - 4) / 0.5, 0, 1) * np.clip((11 - t) / 0.5, 0, 1)
    pulso = np.array([-0.15, 0.005, -0.004, 0.002])[:, None] * forma
    return referencia, pulso


def modelo_lineal(masa, inercias):
    a = np.zeros((12, 12))
    a[:3, 3:6] = a[6:9, 9:12] = np.eye(3)
    a[3:6, 3:6] = -(ARRASTRE / masa) * np.eye(3)
    a[3, 7], a[4, 6] = GRAVEDAD, -GRAVEDAD
    b = np.zeros((12, 4))
    b[5, 0] = 1 / masa
    b[9:12, 1:4] = np.diag(1 / inercias)
    c = np.eye(12)[[0, 1, 2, 8], :]
    discretizado = expm(TS * np.vstack((np.hstack((a, b)), np.zeros((4, 16)))))
    return discretizado[:12, :12], discretizado[:12, 12:], c


def aumentado(nominal, coeficiente, ganancia):
    a, b, c = nominal
    i4 = np.eye(4)
    ao = np.block([
        [a, b, np.zeros((12, 4))],
        [np.zeros((4, 12)), -coeficiente * i4, -i4],
        [np.zeros((4, 12)), i4, np.zeros((4, 4))],
    ])
    return ao, np.vstack((b, np.zeros((8, 4)))), np.pad(c, ((0, 0), (0, 8))), ganancia


def dinamica(x, mando, masa, inercias):
    theta = x[7]
    sf, st, sp = np.sin(x[6:9])
    cf, ct, cp = np.cos(x[6:9])
    eje_empuje = np.array((cp * st * cf + sp * sf, sp * st * cf - cp * sf, ct * cf))
    euler = np.array(((1, sf * np.tan(theta), cf * np.tan(theta)),
                      (0, cf, -sf), (0, sf / ct, cf / ct)))
    v, w = x[3:6], x[9:12]
    aceleracion = (mando[0] * eje_empuje - ARRASTRE * v) / masa
    aceleracion[2] -= GRAVEDAD
    aceleracion_angular = (mando[1:] - np.cross(w, inercias * w)) / inercias
    return np.concatenate((v, aceleracion, euler @ w, aceleracion_angular))


def integrar_rk4(x, mando, masa, inercias, subpasos):
    h = TS / subpasos
    for _ in range(subpasos):
        a = dinamica(x, mando, masa, inercias)
        b = dinamica(x + h * a / 2, mando, masa, inercias)
        c = dinamica(x + h * b / 2, mando, masa, inercias)
        d = dinamica(x + h * c, mando, masa, inercias)
        x = x + h * (a + 2 * b + 2 * c + d) / 6
    return x


def simular(planta, observadores, referencia, avanzar):
    """Ejecuta dos observadores y una planta, igual que simular_dob de MATLAB."""
    x = np.zeros(12)
    zxy, zz = np.zeros(20), np.zeros(20)
    salida = np.empty((4, N))
    estados = np.empty((12, N))
    mandos = np.empty((4, N))
    axy, bxy, cxy, lxy = observadores[0]
    az, bz, cz, lz = observadores[1]
    c = planta[2]
    for k in range(N):
        y = c @ x
        u = -K @ zxy[:12] - zxy[12:16]
        u[0] = (-K @ zz[:12] - zz[12:16])[0]
        e = y - referencia[:, k]
        zxy = axy @ zxy + bxy @ u + lxy @ (e - cxy @ zxy)
        zz = az @ zz + bz @ u + lz @ (e - cz @ zz)
        salida[:, k], estados[:, k], mandos[:, k] = y, x, u
        x = avanzar(x, u, k)
    if not all(np.isfinite(serie).all() for serie in (salida, estados, mandos)):
        raise ValueError('Se encontraron valores no finitos en una corrida.')
    return {'Y': salida, 'X': estados, 'U': mandos}


def correr_planta(masa, inercias, observadores, referencia, pulso):
    planta = modelo_lineal(masa, inercias)
    a, b, _ = planta
    equilibrio = np.array([MASA_NOMINAL * GRAVEDAD, 0.0, 0.0, 0.0])
    desajuste = np.array([(MASA_NOMINAL - masa) * GRAVEDAD, 0.0, 0.0, 0.0])
    lineal = simular(planta, observadores, referencia,
                     lambda x, u, k: a @ x + b @ (u + pulso[:, k] + desajuste))
    lineal0 = simular(planta, observadores, referencia,
                      lambda x, u, k: a @ x + b @ (u + desajuste))

    def no_lineal(perfil, subpasos):
        return simular(planta, observadores, referencia,
                       lambda x, u, k: integrar_rk4(
                           x, equilibrio + u + perfil[:, k], masa, inercias, subpasos))

    no_lineal4 = no_lineal(pulso, 4)
    no_lineal8 = no_lineal(pulso, 8)
    no_lineal0 = no_lineal(np.zeros_like(pulso), 8)
    return planta, (lineal, lineal0, no_lineal4, no_lineal8, no_lineal0)


def radio_compartido(planta, observadores):
    a, b, c = planta
    i4 = np.eye(4)
    f = np.hstack((K, i4, np.zeros((4, 4))))
    sz = np.diag([1, 0, 0, 0])
    h = np.hstack(((i4 - sz) @ f, sz @ f))
    ae = block_diag(*(ao - lo @ co for ao, _, co, lo in observadores))
    be = np.vstack([o[1] for o in observadores])
    le = np.vstack([o[3] for o in observadores])
    lazo = np.block([[a, -b @ h], [le @ c, ae - be @ h]])
    return np.max(np.abs(np.linalg.eigvals(lazo)))


def rmse_xyz(y, r):
    return np.sqrt(np.mean(np.sum((y[:3] - r[:3])**2, axis=0)))


def metricas(planta, observadores, series, referencia, pulso):
    lin, lin0, nl4, nl8, nl0 = series
    error_xyz = lin['Y'][:3] - referencia[:3]
    error = np.linalg.norm(error_xyz, axis=0)
    e0 = MASA_NOMINAL * GRAVEDAD
    empuje_lin = e0 + lin['U'][0]
    lineal = [
        *np.sqrt(np.mean(error_xyz**2, axis=1)), rmse_xyz(lin['Y'], referencia),
        TS * np.sum(error), np.max(error), *np.max(np.rad2deg(np.abs(lin['X'][6:9])), axis=1),
        np.min(empuje_lin), np.max(empuje_lin), np.max(np.abs(lin['U'][1:])),
        rmse_xyz(lin0['Y'], referencia), rmse_xyz(lin['Y'], lin0['Y']),
    ]
    empuje_nl = e0 + nl8['U'][0]
    rk4 = np.linalg.norm(nl8['Y'][:3] - nl4['Y'][:3], axis=0)
    no_lineal = [
        lineal[3], rmse_xyz(nl8['Y'], referencia), rmse_xyz(lin['Y'], nl8['Y']),
        rmse_xyz(nl8['Y'], nl0['Y']), *np.max(np.rad2deg(np.abs(nl8['X'][6:8])), axis=1),
        np.min(empuje_nl), np.min(empuje_nl + pulso[0]), np.max(np.abs(nl8['U'][1:])),
        np.max(rk4), radio_compartido(planta, observadores),
    ]
    return np.array(lineal), np.array(no_lineal)


def verificar_csv(ruta, campos, calculado):
    with ruta.open(encoding='utf-8-sig', newline='') as archivo:
        filas = {fila['ensayo']: fila for fila in csv.DictReader(archivo)}
    orden = [nombre for nombre, _, _ in PLANTAS]
    if filas.keys() != set(orden):
        raise ValueError(f'Variantes inesperadas en {ruta.name}.')
    esperado = [[float(filas[nombre][campo]) for campo in campos] for nombre in orden]
    np.testing.assert_allclose(calculado, esperado, rtol=0, atol=1e-8, err_msg=ruta.name)


def verificar_mat(ruta, recalculado, referencia, pulso):
    resultados = loadmat(ruta, variable_names=['resultados'], simplify_cells=True)['resultados']
    np.testing.assert_allclose(referencia, resultados['config']['r'], rtol=0, atol=1e-12)
    np.testing.assert_allclose(pulso, resultados['pulso_externo'], rtol=0, atol=1e-12)
    for ganancia, campo in ((K, 'K'), (KOB_0, 'Kob_0'), (KOB_OMEGA, 'Kob_omega')):
        np.testing.assert_array_equal(ganancia, resultados['ganancias'][campo])
    guardado = {caso['planta']['nombre']: caso for caso in resultados['casos']}
    error_max = {key: 0.0 for key in ('X', 'Y', 'U')}
    for (nombre, _, _), series in zip(PLANTAS, recalculado, strict=True):
        lin, lin0, nl4, nl8, nl0 = series
        pares = (
            ('lineal', lin, ''),
            ('lineal', {'Y': lin0['Y']}, '0'),
            ('RK4_cuatro', nl4, ''),
            ('no_lineal', nl8, ''),
            ('no_lineal', nl0, '0'),
        )
        for grupo, conjunto, sufijo in pares:
            for clave, calculado in conjunto.items():
                esperado = guardado[nombre][grupo][clave + sufijo]
                np.testing.assert_allclose(calculado, esperado, rtol=0, atol=1e-8,
                                           err_msg=f'{nombre}/{grupo}/{clave}{sufijo}')
                error = np.max(np.abs(calculado - esperado))
                error_max[clave] = max(error_max[clave], error)
    return error_max


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--v41', type=Path, metavar='RUTA',
                        help='Raiz de V4.1 para cotejar los MAT y CSV originales.')
    args = parser.parse_args()
    referencia, pulso = entradas()
    nominal = modelo_lineal(MASA_NOMINAL, np.array(PLANTAS[0][2]))
    observadores = (aumentado(nominal, -2 * np.cos(0.05), KOB_OMEGA),
                    aumentado(nominal, -2.0, KOB_0))
    lineales, no_lineales, recalculado = [], [], []
    for _, masa, inercias in PLANTAS:
        planta, series = correr_planta(masa, np.array(inercias), observadores, referencia, pulso)
        lineal, no_lineal = metricas(planta, observadores, series, referencia, pulso)
        lineales.append(lineal)
        no_lineales.append(no_lineal)
        recalculado.append(series)
    no_lineales = np.array(no_lineales)
    np.testing.assert_allclose(lineales, MATLAB_LINEAL, rtol=0, atol=1e-8)
    np.testing.assert_allclose(no_lineales, MATLAB_NO_LINEAL, rtol=0, atol=1e-8)
    if not (np.max(no_lineales[:, 9]) < 1e-9 and np.max(no_lineales[:, 10]) < 1):
        raise ValueError('Fallo el cotejo de RK4 o del radio espectral.')
    maximo_mm = 1000 * np.max(no_lineales[:, 2])
    if f'{maximo_mm:.3f}' != '0.071':
        raise ValueError('El RMSE entre respuestas difiere del manuscrito.')
    print('A3 | Cono suave | 3 plantas, 15 corridas, 900 muestras por corrida.')
    print('Planta         RMSE lineal [m]  RMSE no lineal [m]  RMSE diferencia [mm]')
    for (nombre, _, _), valores in zip(PLANTAS, no_lineales, strict=True):
        print(f'{nombre:<14} {valores[0]:>15.9f} {valores[1]:>19.9f} {1000*valores[2]:>20.9f}')
    print(f'Maximo: {maximo_mm:.11f} mm. Redondeo del PDF: {maximo_mm:.3f} mm.')
    print(f'Mayor diferencia de posicion RK4 (4 y 8 subpasos): {max(no_lineales[:, 9]):.3e} m.')
    print('Metricas recalculadas y cotejadas con los valores MATLAB incorporados.')

    if args.v41 is not None:
        datos = args.v41 / 'resultados_validacion'
        verificar_csv(datos / 'verificacion_A3_lineal.csv', CAMPOS_LINEALES, lineales)
        verificar_csv(datos / 'verificacion_A3_no_lineal.csv', CAMPOS_NO_LINEALES, no_lineales)
        errores = verificar_mat(datos / 'verificacion_A3_no_lineal.mat', recalculado,
                                referencia, pulso)
        print('Cotejo con los MAT y CSV de V4.1: 3 de 3 plantas.')
        print('Diferencia maxima de X, Y y U:', ', '.join(
            f'{clave}={error:.3e}' for clave, error in errores.items()))


if __name__ == '__main__':
    main()

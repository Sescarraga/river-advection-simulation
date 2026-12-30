"""Experimentos de advección en un río. Ejecutar: python transporte.py"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.optimize import brentq

L, T, Q = 1000., 420., 12.
ESTACION = 600.
CARPETA = Path(__file__).resolve().parent / "resultados"


def pulso(x):
    """Campana compacta C3, en mg/L, con soporte entre 100 y 300 m."""
    return np.maximum(0., 1. - ((x - 200.) / 100.)**2)**4


def velocidad_a(x):
    return 1. + 0.0005*x


def velocidad_b(x):
    return 1.15 + 0.28*np.sin(2*np.pi*x/L) - 0.35*np.exp(-((x-550.)/110.)**2)


def exacta_a(x, t):
    pie = x*np.exp(-0.0005*t) + np.expm1(-0.0005*t)/0.0005
    return np.where(pie >= 0., pulso(pie), 0.)


def viaje(origen, destino):
    return quad(lambda x: 1./velocidad_b(x), origen, destino,
                epsabs=1e-10, epsrel=1e-12)[0]


def referencia_b(x, t):
    """Integra el tiempo de viaje e invierte en el intervalo físico."""
    if viaje(0., x) <= t:
        return 0.
    pie = brentq(lambda s: viaje(s, x)-t, 0., x, xtol=1e-10)
    return pulso(pie)


def paso(u, nu, entrada):
    siguiente = np.empty_like(u)
    siguiente[1:] = u[1:] + nu*(u[:-1] - u[1:])
    siguiente[0] = entrada
    return siguiente


def resolver(n, velocidad, inicial=pulso, entrada=lambda t: 0.,
             tiempo=T, cfl=0.8, estacion=ESTACION):
    if n < 1 or tiempo <= 0 or not 0 < cfl <= 1:
        raise ValueError("Se requiere N positivo, tiempo positivo y CFL en (0,1].")
    x = np.linspace(0., L, n+1)
    h = L/n
    a = velocidad(x)
    if np.any(~np.isfinite(a)) or np.any(a <= 0):
        raise ValueError("Este esquema requiere flujo positivo.")
    m = int(np.ceil(tiempo*np.max(a)/(cfl*h)))
    k = tiempo/m
    nu = k*a[1:]/h
    u = np.array(inicial(x), dtype=float)
    if not np.isclose(u[0], entrada(0)):
        raise ValueError("Datos incompatibles en la esquina inicial.")
    tiempos = np.linspace(0, tiempo, m+1)
    sensor = np.empty(m+1)
    sensor[0] = np.interp(estacion, x, u)
    # A(x)*u en g/m cuando u se expresa en mg/L (= g/m3).
    masas = Q*h*np.sum(u[1:]/a[1:])
    intercambio = 0.
    balance = 0.
    for i, t in enumerate(tiempos[1:], 1):
        intercambio += k*Q*(u[0]-u[-1])
        u = paso(u, nu, entrada(t))
        sensor[i] = np.interp(estacion, x, u)
        masa = Q*h*np.sum(u[1:]/a[1:])
        balance = max(balance, abs(masa-masas-intercambio))
    return x, u, tiempos, sensor, balance


def guardar(nombre, cabecera, filas):
    with (CARPETA / (nombre+".csv")).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cabecera)
        w.writerows(filas)


def figura(fig, nombre):
    fig.tight_layout()
    fig.savefig(CARPETA / (nombre+".pdf"), bbox_inches="tight")
    plt.close(fig)


def experimentos():
    CARPETA.mkdir(exist_ok=True)
    niveles = [50, 100, 200, 400, 800, 1600, 3200]
    filas_a, filas_b = [], []
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.5))
    fig_b, bx = plt.subplots(1, 2, figsize=(9.2, 3.5))
    xg = np.linspace(0, L, 501)
    fig_g, gx = plt.subplots(1, 2, figsize=(9.2, 3.4))
    for v, nombre, estilo in [(velocidad_a, "A", "--"), (velocidad_b, "B", "-")]:
        gx[0].plot(xg, v(xg), estilo, label="Caso "+nombre)
        gx[1].plot(xg, Q/v(xg), estilo, label="Caso "+nombre)
    for eje, unidad in zip(gx, ["Velocidad (m/s)", "Área transversal (m²)"]):
        eje.set(xlabel="Posición (m)", ylabel=unidad)
        eje.grid(alpha=.25)
        eje.legend()
    figura(fig_g, "geometria")
    # Referencia por cuadratura sólo en los nodos usados para contrastar.
    xr = np.linspace(0, L, 201)
    ref = np.array([referencia_b(s, T) for s in xr])
    tp = viaje(200., ESTACION)
    for n in niveles:
        x, u, t, sensor, _ = resolver(n, velocidad_a)
        e = u-exacta_a(x,T)
        einf, e2 = np.max(abs(e)), np.sqrt(L/n*np.sum(e**2))
        prev = filas_a[-1] if filas_a else None
        filas_a.append([n, L/n, len(t)-1, einf,
                        np.log2(prev[3]/einf) if prev else None, e2,
                        np.log2(prev[5]/e2) if prev else None])
        if n in (100, 800):
            ax[0].plot(x, u, "--" if n==100 else ":", label=f"N = {n}")
        x, u, t, sensor, bal = resolver(n, velocidad_b)
        evaluacion = np.interp(xr,x,u)
        filas_b.append([n, len(t)-1, max(abs(evaluacion-ref)), max(sensor),
                        t[np.argmax(sensor)], bal])
        if n in (100, 800):
            bx[0].plot(x,u,"--" if n==100 else ":",label=f"N = {n}")
            bx[1].plot(t,sensor,"--" if n==100 else ":",label=f"N = {n}")
    ax[0].plot(x,exacta_a(x,T),"k-",lw=1,label="Exacta")
    ax[0].set(xlim=(480,850),xlabel="Posición (m)",ylabel="Concentración (mg/L)")
    h,err = np.array(filas_a,dtype=float)[:,[1,3]].T
    ax[1].loglog(h,err,"o-",label="Error máximo")
    ax[1].loglog(h,h*err[-1]/h[-1],"k--",label="Pendiente 1")
    ax[1].set(xlabel="Paso espacial (m)",ylabel="Error máximo (mg/L)")
    bx[0].plot(xr,ref,"k-",lw=1,label="Características")
    bx[0].set(xlim=(450,850),xlabel="Posición (m)",ylabel="Concentración (mg/L)")
    tr=np.linspace(150,T,251)
    bx[1].plot(tr,[referencia_b(ESTACION,s) for s in tr],"k-",lw=1,label="Características")
    bx[1].set(xlim=(180,T),xlabel="Tiempo (s)",ylabel="Lectura a 600 m (mg/L)")
    for eje in [*ax,*bx]:
        eje.grid(alpha=.25)
        eje.legend(fontsize=8)
    figura(fig,"caso_A")
    figura(fig_b,"caso_B")
    guardar("caso_A",["N","h_m","M","Einf","pinf","E2h","p2"],filas_a)
    guardar("caso_B",["N","M","discrepancia_201","pico_mg_L","t_pico_s","balance_g"],filas_b)
    # Perfil que recorre toda la malla, con frontera temporal no constante.
    x,u,t,_,_=resolver(100,lambda x: np.ones_like(x), lambda x: x/L,
                       lambda t:-t/L,tiempo=100,cfl=1.)
    assert np.max(abs(u-(x-100)/L)) < 1e-13
    assert filas_a[-1][4] > .9 and filas_a[-1][6] > .9
    assert max(r[-1] for r in filas_b) < 1e-8
    # Barrido CFL a h fijo y prueba local con un salto de 0 a 1.
    barrido=[]
    for c in [.25,.5,.8,1.]:
        x,u,t,_,_=resolver(200,velocidad_a,cfl=c)
        barrido.append([c,len(t)-1,t[1],np.max(abs(u-exacta_a(x,T)))])
    guardar("sensibilidad",["CFL_objetivo","M","k_s","Einf"],barrido)
    print("A:",filas_a,"\nB:",filas_b,"\nCFL:",barrido)
    print("Tiempo del pico por características (s):", tp)


if __name__ == "__main__":
    experimentos()

#!/usr/bin/env python3
"""
23_anim_surfspeed_wind.py -- Animacion: rapidez superficial (|u_sup|) en mapa de
color con el forzamiento de estres de viento (tau_x, tau_y) superpuesto como
vectores. Lee la salida del forward de produccion (run/diag_vel.*) y los archivos
de viento (input/windx,windy.bin). Canyon de Todos Santos, Ensenada.

Salida: tools/anim_surfspeed_wind.gif
"""
import os, glob, copy, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

EXP = '/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx'
NX, NY, NZ = 252, 192, 56
DT = 30.0                      # s
FORC_PERIOD = 86400.0          # s (viento diario)
FORC_CYCLE  = 1382400.0        # s (16 dias)
EVENT_D0, EVENT_D1 = 12.5, 15.5   # ventana de evento omega (dias)

# --- malla (estirada) -> centros y bordes en km ---
dx = np.fromfile(f'{EXP}/input/delX.bin', '>f4').astype('f8')
dy = np.fromfile(f'{EXP}/input/delY.bin', '>f4').astype('f8')
xg = np.concatenate([[0], np.cumsum(dx)]) / 1e3      # bordes X (km)
yg = np.concatenate([[0], np.cumsum(dy)]) / 1e3      # bordes Y (km)
xc = 0.5*(xg[:-1]+xg[1:]); yc = 0.5*(yg[:-1]+yg[1:]) # centros (km)

# --- mascara de tierra (bathy>=0) ---
bathy = np.fromfile(f'{EXP}/input/bathy.bin', '>f4').reshape(NY, NX)
land = bathy >= 0.0

# --- viento: 16 registros diarios (tau_x, tau_y) ---
wx = np.fromfile(f'{EXP}/input/windx.bin', '>f4').reshape(-1, NY, NX).astype('f8')
wy = np.fromfile(f'{EXP}/input/windy.bin', '>f4').reshape(-1, NY, NX).astype('f8')
NWIND = wx.shape[0]

def wind_at(t_sec):
    """interpola linealmente el viento (ciclico) al tiempo t (s)."""
    frac = (t_sec % FORC_CYCLE) / FORC_PERIOD
    i0 = int(np.floor(frac)) % NWIND
    i1 = (i0 + 1) % NWIND
    w = frac - np.floor(frac)
    return (1-w)*wx[i0] + w*wx[i1], (1-w)*wy[i0] + w*wy[i1]

# --- lista de snapshots de velocidad ---
files = sorted(glob.glob(f'{EXP}/run/diag_vel.*.data'))
steps = [int(os.path.basename(f).split('.')[1]) for f in files]
print(f'{len(files)} snapshots, paso {steps[0]}..{steps[-1]}')

def surf_speed(f):
    """rapidez superficial centrada en celda (m/s) con mascara de tierra."""
    mm = np.memmap(f, dtype='>f4', mode='r', shape=(3, NZ, NY, NX))
    u = np.array(mm[0, 0], dtype='f8'); v = np.array(mm[1, 0], dtype='f8')
    del mm
    uc = u.copy(); uc[:, :-1] = 0.5*(u[:, :-1] + u[:, 1:])   # u a centro
    vc = v.copy(); vc[:-1, :] = 0.5*(v[:-1, :] + v[1:, :])   # v a centro
    sp = np.sqrt(uc**2 + vc**2)
    sp[land] = np.nan
    return sp

# --- figura ---
plt.rcParams.update({'font.size': 10})
fig, ax = plt.subplots(figsize=(7.2, 6.0))
cmap = copy.copy(plt.cm.get_cmap('turbo')); cmap.set_bad('0.6')   # tierra gris
VMAX = 0.8                                               # m/s (buen contraste)
pm = ax.pcolormesh(xg, yg, surf_speed(files[0]), cmap=cmap, vmin=0, vmax=VMAX, shading='flat')
cb = fig.colorbar(pm, ax=ax, shrink=0.85, pad=0.02); cb.set_label('rapidez superficial |u| (m s$^{-1}$)')

# quiver de viento (decimado)
sk = 14
Xq, Yq = np.meshgrid(xc[::sk], yc[::sk])
wxx, wyy = wind_at(steps[0]*DT)
qv = ax.quiver(Xq, Yq, wxx[::sk, ::sk], wyy[::sk, ::sk], color='k',
               scale=3.0, width=0.0035, alpha=0.85)
ax.quiverkey(qv, 0.86, 1.03, 0.2, r'$\tau=0.2$ N m$^{-2}$', labelpos='E', coordinates='axes')

ax.set_xlabel('x (km)'); ax.set_ylabel('y (km)')
ax.set_aspect('equal'); ax.set_xlim(xg[0], xg[-1]); ax.set_ylim(yg[0], yg[-1])
ttl = ax.set_title('')

def update(k):
    f = files[k]; t = steps[k]*DT; day = t/86400.0
    pm.set_array(surf_speed(f).ravel())
    wxx, wyy = wind_at(t)
    qv.set_UVC(wxx[::sk, ::sk], wyy[::sk, ::sk])
    ev = ' [VENTANA EVENTO]' if EVENT_D0 <= day <= EVENT_D1 else ''
    ttl.set_text(f'Canyon Todos Santos  -  rapidez superficial + estres de viento\n'
                 f'dia {day:5.2f}  (paso {steps[k]}){ev}')
    return pm, qv, ttl

print('renderizando GIF...')
anim = FuncAnimation(fig, update, frames=len(files), blit=False)
out = f'{EXP}/tools/anim_surfspeed_wind.gif'
anim.save(out, writer=PillowWriter(fps=8), dpi=90)
print('LISTO:', out)

#!/usr/bin/env python3
"""
24_plot_sensitivity.py -- Mapas de SENSIBILIDAD adjunta del costo omega
(transporte profundo up-canyon de trazador, ventana dias 12.5-15.5) respecto a
los controles, leidos de run_ad/adxx_*.0000000000.data (float64 big-endian).

  adxx_theta  = d(omega)/d(T_inicial)   [3D]
  adxx_diffkr = d(omega)/d(kv vertical) [3D]
  adxx_fu/fv  = d(omega)/d(tau_x,tau_y) [2D]

Salidas (tools/):
  sens_theta.png, sens_diffkr.png  -> mapa horizontal al nivel mas sensible + corte vertical
  sens_wind.png                    -> d/dtau_x, d/dtau_y y magnitud
"""
import os, re, copy, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

EXP='/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx'; RUN=f'{EXP}/run_ad'
NX,NY,NR=252,288,56

# --- malla (km) + profundidades ---
dx=np.fromfile(f'{EXP}/input/delX.bin','>f4').astype('f8')
dy=np.fromfile(f'{EXP}/input/delY.bin','>f4').astype('f8')
xg=np.concatenate([[0],np.cumsum(dx)])/1e3; yg=np.concatenate([[0],np.cumsum(dy)])/1e3
xc=0.5*(xg[:-1]+xg[1:]); yc=0.5*(yg[:-1]+yg[1:])
delr=[]; grab=False
for l in open(f'{EXP}/input_ad/data').read().splitlines():
    if 'delR=' in l: grab=True; l=l.split('delR=')[1]
    if grab:
        nums=re.findall(r'\d+\.\d+|\d+\.',l)
        if not nums and delr: break
        delr+=[float(x) for x in nums]
        if len(delr)>=NR: break
delr=np.array(delr[:NR]); zc=np.cumsum(delr)-delr/2     # prof. centro (m)
zg=np.concatenate([[0],np.cumsum(delr)])               # bordes (m)

# --- batimetria / mascaras ---
bathy=np.fromfile(f'{EXP}/input/bathy.bin','>f4').reshape(NY,NX).astype('f8')
depth=-bathy; land2d=bathy>=0
wet3d=zc[:,None,None]<depth[None,:,:]                  # True si celda esta en agua

# --- curtain (costo) ---
cw=np.fromfile(f'{EXP}/input_ad/curtain_w.bin','>f4').reshape(NY,NX)
cj,ci=np.where(cw!=0)
cj0=int(round(cj.mean())); ci_lo,ci_hi=ci.min(),ci.max()   # fila central y extension i

def rd3(name): return np.fromfile(f'{RUN}/{name}.0000000000.data','>f8').reshape(NR,NY,NX)
def rd2(name): return np.fromfile(f'{RUN}/{name}.0000000000.data','>f8').reshape(NY,NX)

def slim(a):
    """limite simetrico robusto (98 pct de |a| sobre celdas mojadas no nulas)."""
    v=np.abs(a[(a!=0)&np.isfinite(a)])
    return np.percentile(v,98) if v.size else 1.0

def hmap(ax,fld2d,vmax,title,land=land2d):
    f=np.where(land,np.nan,fld2d)
    cmap=copy.copy(plt.cm.RdBu_r); cmap.set_bad('0.6')
    pm=ax.pcolormesh(xg,yg,f,cmap=cmap,norm=TwoSlopeNorm(0,-vmax,vmax),shading='flat')
    ax.plot(xc[ci],yc[cj],'k.',ms=3)                 # curtain
    ax.set_aspect('equal'); ax.set_xlabel('x (km)'); ax.set_ylabel('y (km)'); ax.set_title(title)
    return pm

# ============ 3D: theta y diffkr ============
for ctrl,lab,unit in [('adxx_theta','T inicial','omega / $^\\circ$C'),
                       ('adxx_diffkr','difusividad vertical $\\kappa_v$','omega / (m$^2$s$^{-1}$)')]:
    a=rd3(ctrl); a[~wet3d]=0.0
    kcol=np.argmax(np.abs(a).sum(axis=(1,2)))        # nivel de mayor sensibilidad integrada
    vmax=slim(a)
    fig,ax=plt.subplots(1,2,figsize=(13,5.2))
    pm=hmap(ax[0],a[kcol],vmax,f'd(omega)/d({lab})\nnivel mas sensible k={kcol+1} (~{zc[kcol]:.0f} m)')
    fig.colorbar(pm,ax=ax[0],shrink=.8,label=unit)
    # corte vertical x-z en la fila de la curtain
    sec=a[:,cj0,:]; secm=np.where(wet3d[:,cj0,:],sec,np.nan)
    cmap=copy.copy(plt.cm.RdBu_r); cmap.set_bad('0.6')
    pm2=ax[1].pcolormesh(xg,zg,secm,cmap=cmap,norm=TwoSlopeNorm(0,-vmax,vmax),shading='flat')
    ax[1].plot(xc[ci_lo:ci_hi+1],np.full(ci_hi-ci_lo+1,zc[kcol]),'k_',ms=4)
    ax[1].axvspan(xc[ci_lo],xc[ci_hi],color='k',alpha=.06)
    ax[1].invert_yaxis(); ax[1].set_xlabel('x (km)'); ax[1].set_ylabel('profundidad (m)')
    ax[1].set_title(f'corte vertical en y={yc[cj0]:.0f} km (fila curtain)')
    fig.colorbar(pm2,ax=ax[1],shrink=.8,label=unit)
    fig.suptitle(f'Sensibilidad del transporte up-canyon a {lab}',fontweight='bold')
    fig.tight_layout(); out=f'{EXP}/tools/sens_{ctrl.split("_")[1]}.png'
    fig.savefig(out,dpi=110); plt.close(fig); print('LISTO',out,f'(k*={kcol+1}, ~{zc[kcol]:.0f} m, vmax={vmax:.2e})')

# ============ 2D: viento ============
fu=rd2('adxx_fu'); fv=rd2('adxx_fv'); mag=np.sqrt(fu**2+fv**2)
fig,ax=plt.subplots(1,3,figsize=(16,5))
vmx=max(slim(fu),slim(fv))
p0=hmap(ax[0],fu,vmx,'d(omega)/d($\\tau_x$)  (estres zonal)')
p1=hmap(ax[1],fv,vmx,'d(omega)/d($\\tau_y$)  (estres meridional)')
mm=np.where(land2d,np.nan,mag); cmap=copy.copy(plt.cm.viridis); cmap.set_bad('0.6')
p2=ax[2].pcolormesh(xg,yg,mm,cmap=cmap,vmin=0,vmax=slim(mag),shading='flat')
ax[2].plot(xc[ci],yc[cj],'r.',ms=3); ax[2].set_aspect('equal'); ax[2].set_xlabel('x (km)'); ax[2].set_title('|sensibilidad al viento|')
for p,a_ in [(p0,ax[0]),(p1,ax[1])]: fig.colorbar(p,ax=a_,shrink=.8)
fig.colorbar(p2,ax=ax[2],shrink=.8)
fig.suptitle('Sensibilidad del transporte up-canyon al estres de viento',fontweight='bold')
fig.tight_layout(); out=f'{EXP}/tools/sens_wind.png'; fig.savefig(out,dpi=110); plt.close(fig); print('LISTO',out)

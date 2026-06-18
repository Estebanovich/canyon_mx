#!/usr/bin/env python3
"""
26_sens_scaled_boundary.py
(1) Escala cada sensibilidad por la amplitud fisica del control (sigma) -> todo en
    unidades de omega, comparable entre T, kv y viento. Rankea por contribucion a
    la incertidumbre de omega.
(2) Diagnostico de FRONTERA: marca las fronteras abiertas + sponge (6 celdas) sobre
    el mapa de palanca total y cuantifica que fraccion de la sensibilidad vive en/
    cerca de la frontera (->controlado por GLORYS) vs interior. Muestra OBSt (T sur).
Salidas: tools/sens_scaled.png, tools/sens_boundary.png
"""
import re, copy, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
EXP='/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx'; RUN=f'{EXP}/run_ad'
NX,NY,NR=252,192,56
SIG_T, SIG_K, SIG_TX, SIG_TY = 0.5, 1e-4, 0.024, 0.061   # degC, m2/s, N/m2, N/m2
SPONGE=6

# malla + prof
dx=np.fromfile(f'{EXP}/input/delX.bin','>f4').astype('f8'); dy=np.fromfile(f'{EXP}/input/delY.bin','>f4').astype('f8')
xg=np.concatenate([[0],np.cumsum(dx)])/1e3; yg=np.concatenate([[0],np.cumsum(dy)])/1e3
xc=.5*(xg[:-1]+xg[1:]); yc=.5*(yg[:-1]+yg[1:])
delr=[]; grab=False
for l in open(f'{EXP}/input_ad/data').read().splitlines():
    if 'delR=' in l: grab=True; l=l.split('delR=')[1]
    if grab:
        nums=re.findall(r'\d+\.\d+|\d+\.',l)
        if not nums and delr: break
        delr+=[float(x) for x in nums]
        if len(delr)>=NR: break
delr=np.array(delr[:NR]); zc=np.cumsum(delr)-delr/2
bathy=np.fromfile(f'{EXP}/input/bathy.bin','>f4').reshape(NY,NX).astype('f8'); depth=-bathy; land=bathy>=0
wet=zc[:,None,None]<depth[None,:,:]
cw=np.fromfile(f'{EXP}/input_ad/curtain_w.bin','>f4').reshape(NY,NX); cj,ci=np.where(cw!=0)

def rd3(n): a=np.fromfile(f'{RUN}/{n}.0000000000.data','>f8').reshape(NR,NY,NX); a[~wet]=0; return a
def rd2(n): return np.fromfile(f'{RUN}/{n}.0000000000.data','>f8').reshape(NY,NX)
T=rd3('adxx_theta')*SIG_T; K=rd3('adxx_diffkr')*SIG_K
FU=rd2('adxx_fu')*SIG_TX; FV=rd2('adxx_fv')*SIG_TY

# ---- ranking (en unidades de omega) ----
def L2(*xs): return np.sqrt(sum((x**2).sum() for x in xs))
def L1(*xs): return sum(np.abs(x).sum() for x in xs)
def rms(*xs):
    n=sum(np.isfinite(x).sum() for x in xs); return np.sqrt(sum((x**2).sum() for x in xs)/max(n,1))
rk={'T inicial':(L2(T),L1(T),rms(T)),'kv':(L2(K),L1(K),rms(K)),'viento':(L2(FU,FV),L1(FU,FV),rms(FU,FV))}
print('CONTROL        L2(incert.->omega)   L1(peor caso)    RMS por punto')
for k,(a,b,c) in rk.items(): print(f'{k:12s}  {a:14.4e}   {b:14.4e}   {c:12.4e}')

# campos 2D para mapas: integral vertical con signo (omega)
Tcol=(T).sum(0); Kcol=(K).sum(0); Wmag=np.sqrt(FU**2+FV**2)
def hm(ax,f,v,ttl,div=True,land_=land):
    g=np.where(land_,np.nan,f)
    if div:
        cmap=copy.copy(plt.cm.RdBu_r); cmap.set_bad('0.6'); nm=TwoSlopeNorm(0,-v,v)
        pm=ax.pcolormesh(xg,yg,g,cmap=cmap,norm=nm,shading='flat')
    else:
        cmap=copy.copy(plt.cm.magma); cmap.set_bad('0.6')
        pm=ax.pcolormesh(xg,yg,g,cmap=cmap,vmin=0,vmax=v,shading='flat')
    ax.plot(xc[ci],yc[cj],'c.',ms=2.5); ax.set_aspect('equal'); ax.set_xlabel('x (km)'); ax.set_title(ttl)
    return pm

# ===== FIG 1: escalado comparable =====
vmax=np.percentile(np.abs(np.concatenate([Tcol[~land],Kcol[~land]])),98)
fig,ax=plt.subplots(1,3,figsize=(16,5))
hm(ax[0],Tcol,vmax,f'$\\sigma_T\\,\\partial\\omega/\\partial T$  ($\\sigma_T$={SIG_T}$^\\circ$C)\nintegral vertical')
hm(ax[1],Kcol,vmax,f'$\\sigma_\\kappa\\,\\partial\\omega/\\partial\\kappa_v$  ($\\sigma_\\kappa$={SIG_K:g})\nintegral vertical')
pm=hm(ax[2],Wmag,np.percentile(Wmag[~land],98),f'$|\\sigma_\\tau\\,\\partial\\omega/\\partial\\tau|$  ($\\sigma_\\tau$~0.05 N/m$^2$)',div=False)
ax[0].set_ylabel('y (km)')
fig.colorbar(plt.cm.ScalarMappable(norm=TwoSlopeNorm(0,-vmax,vmax),cmap='RdBu_r'),ax=ax[:2],shrink=.7,label='$\\Delta\\omega$ (unidades de omega)')
fig.colorbar(pm,ax=ax[2],shrink=.7,label='$\\Delta\\omega$')
order=sorted(rk,key=lambda k:rk[k][0],reverse=True)
fig.suptitle('Sensibilidad ESCALADA por amplitud fisica (comparable).  '
             f'Ranking incertidumbre->omega:  '+' > '.join(f'{k} ({rk[k][0]:.1e})' for k in order),fontweight='bold')
fig.tight_layout(); fig.savefig(f'{EXP}/tools/sens_scaled.png',dpi=110); plt.close(fig); print('LISTO sens_scaled.png')

# ===== FIG 2: diagnostico de frontera =====
# mascara de zona-sponge (6 celdas hacia adentro de cada frontera ABIERTA)
sp=np.zeros((NY,NX),bool)
sp[:SPONGE,:]=True                 # SUR (toda)
sp[:, :SPONGE]=True                # OESTE (toda)
sp[NY-SPONGE:, :118]=True          # NORTE (i<118)
sp[:12, NX-SPONGE:]=True           # ESTE (j<12, esquina SE)
# palanca total (suma de |sensibilidad escalada| de los 3 controles), 2D
lev=np.abs(Tcol)+np.abs(Kcol)+Wmag; lev[land]=0
tot=lev.sum(); f_sp=lev[sp].sum()/tot
# distancia (km) de cada celda a la frontera SUR (y) y fraccion dentro de bandas
ydist=yc[:,None]*np.ones((NY,NX))
f_y10=lev[ydist<10].sum()/tot; f_y20=lev[ydist<20].sum()/tot; f_y40=lev[ydist<40].sum()/tot
cy=(lev*yc[:,None]).sum()/tot; cx=(lev*xc[None,:]).sum()/tot   # centroide de palanca
print(f'FRONTERA: %palanca en sponge(6cel)={f_sp*100:.0f}%  y<10km={f_y10*100:.0f}%  y<20km={f_y20*100:.0f}%  y<40km={f_y40*100:.0f}%')
print(f'centroide de palanca: x={cx:.0f} km, y={cy:.0f} km  (frontera sur en y=0)')

fig,ax=plt.subplots(1,2,figsize=(14,5.6))
cmap=copy.copy(plt.cm.magma); cmap.set_bad('0.6')
pm=ax[0].pcolormesh(xg,yg,np.where(land,np.nan,lev),cmap=cmap,vmin=0,vmax=np.percentile(lev[lev>0],98),shading='flat')
# dibujar fronteras abiertas (lineas) y sponge (banda)
ax[0].axhline(yg[0],color='lime',lw=2); ax[0].axvline(xg[0],color='lime',lw=2)
ax[0].plot([xg[0],xg[118]],[yg[-1],yg[-1]],color='lime',lw=2)
ax[0].plot([xg[-1],xg[-1]],[yg[0],yg[12]],color='lime',lw=2)
ax[0].axhline(yc[SPONGE],color='lime',ls='--',lw=1); ax[0].axvline(xc[SPONGE],color='lime',ls='--',lw=1)
ax[0].plot(xc[ci],yc[cj],'c.',ms=3,label='curtain'); ax[0].plot(cx,cy,'w*',ms=16,mec='k',label='centroide palanca')
ax[0].set_aspect('equal'); ax[0].set_xlabel('x (km)'); ax[0].set_ylabel('y (km)'); ax[0].legend(loc='upper left',fontsize=8)
ax[0].set_title(f'Palanca total |$\\sigma\\partial\\omega/\\partial$ctrl| + fronteras abiertas (verde)\n'
                f'{f_sp*100:.0f}% en sponge, {f_y20*100:.0f}% en y<20 km del borde sur')
fig.colorbar(pm,ax=ax[0],shrink=.8)
# GLORYS frontera sur T (x,z): el agua que entra
obst=np.fromfile(f'{EXP}/input_ad/OBSt.bin','>f4').reshape(-1,NR,NX); obst_m=obst.mean(0)   # media temporal
obm=np.ma.masked_where(obst_m==0,obst_m)
pc=ax[1].pcolormesh(xg,np.concatenate([[0],np.cumsum(delr)]),obm,cmap='turbo',shading='flat')
ax[1].invert_yaxis(); ax[1].set_ylim(600,0); ax[1].set_xlabel('x (km)'); ax[1].set_ylabel('profundidad (m)')
ax[1].set_title('GLORYS prescrito en frontera SUR: T(x,z) (media)\n(el agua que entra por el sur)')
fig.colorbar(pc,ax=ax[1],shrink=.8,label='T ($^\\circ$C)')
fig.suptitle('Diagnostico: la palanca, ¿interior o pegada a la frontera abierta?',fontweight='bold')
fig.tight_layout(); fig.savefig(f'{EXP}/tools/sens_boundary.png',dpi=110); plt.close(fig); print('LISTO sens_boundary.png')

#!/usr/bin/env python3
"""
25_anim_sensitivity_depth.py -- Animacion de BARRIDO EN PROFUNDIDAD de la
sensibilidad adjunta 3D: d(omega)/d(T_inicial) y d(omega)/d(kv) nivel por nivel,
de superficie a fondo. Revela en que profundidad se concentra la palanca sobre el
transporte up-canyon. Salida: tools/anim_sensitivity_depth.gif
"""
import re, copy, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.animation import FuncAnimation, PillowWriter

EXP='/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx'; RUN=f'{EXP}/run_ad'
NX,NY,NR=252,192,56; KMAX=46            # hasta ~1300 m (debajo casi todo es tierra)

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
zc=np.cumsum(np.array(delr[:NR]))-np.array(delr[:NR])/2
bathy=np.fromfile(f'{EXP}/input/bathy.bin','>f4').reshape(NY,NX).astype('f8'); depth=-bathy
cw=np.fromfile(f'{EXP}/input_ad/curtain_w.bin','>f4').reshape(NY,NX); cj,ci=np.where(cw!=0)

def rd3(n): return np.fromfile(f'{RUN}/{n}.0000000000.data','>f8').reshape(NR,NY,NX)
T=rd3('adxx_theta'); K=rd3('adxx_diffkr')
wet=zc[:,None,None]<depth[None,:,:]
T[~wet]=0; K[~wet]=0
def vlim(a): v=np.abs(a[a!=0]); return np.percentile(v,99)
vT,vK=vlim(T),vlim(K)

def msk(a3,k): return np.where(wet[k],a3[k],np.nan)
cmap=copy.copy(plt.cm.RdBu_r); cmap.set_bad('0.7')
fig,ax=plt.subplots(1,2,figsize=(12,5.4))
pms=[]
for axi,(a,v,ttl) in zip(ax,[(T,vT,'d(omega)/d(T inicial)'),(K,vK,'d(omega)/d($\\kappa_v$)')]):
    pm=axi.pcolormesh(xg,yg,msk(a,0),cmap=cmap,norm=TwoSlopeNorm(0,-v,v),shading='flat')
    axi.plot(xc[ci],yc[cj],'k.',ms=2.5); axi.set_aspect('equal')
    axi.set_xlabel('x (km)'); axi.set_title(ttl); fig.colorbar(pm,ax=axi,shrink=.8); pms.append(pm)
ax[0].set_ylabel('y (km)')
sup=fig.suptitle('',fontweight='bold')

def update(k):
    pms[0].set_array(msk(T,k).ravel()); pms[1].set_array(msk(K,k).ravel())
    nwet=int(wet[k].sum())
    sup.set_text(f'Sensibilidad adjunta -- barrido en profundidad   nivel k={k+1}  z~{zc[k]:.0f} m  '
                 f'({nwet} celdas en agua)')
    return pms

print('renderizando...')
anim=FuncAnimation(fig,update,frames=KMAX,blit=False)
out=f'{EXP}/tools/anim_sensitivity_depth.gif'
anim.save(out,writer=PillowWriter(fps=3),dpi=95)
print('LISTO',out)

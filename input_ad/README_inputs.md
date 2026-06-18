# canyon_mx adjoint input_ad notes

- `delX.bin delY.bin bathy.bin T_ini.bin S_ini.bin` are symlinks to ../input/ (forward grid + GLORYS IC).
- `ones_64b.bin` (NOT committed, 21 MB) is the unit control-weight for xx_genarr3d. Regenerate with:
    python -c "import numpy as np; np.ones((56,192,252),'>f8').tofile('ones_64b.bin')"
  (shape = (Nr,Ny,Nx) float64 big-endian; required size 21,676,032 bytes for this grid).

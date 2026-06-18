CBOP
C    !ROUTINE: SIZE.h
C    !INTERFACE:
C    include SIZE.h
C    !DESCRIPTION: \bv
C     *==========================================================*
C     | SIZE.h Declare size of underlying computational grid.
C     *==========================================================*
C     canyon_mx: Nx=240, Ny=160, Nr=43; dx=dy=300 m.
C     MPI 6 x 4 = 24 ranks, tiles 42 x 48 (nProc must equal mpirun -n).
C     Enlarged stretched grid: Nx=252, Ny=192 (was 240x160). delX/delY from delXFile/delYFile.
C     \ev
CEOP
      INTEGER sNx
      INTEGER sNy
      INTEGER OLx
      INTEGER OLy
      INTEGER nSx
      INTEGER nSy
      INTEGER nPx
      INTEGER nPy
      INTEGER Nx
      INTEGER Ny
      INTEGER Nr
      PARAMETER (
     &           sNx =   42,
     &           sNy =   72,
     &           OLx =    3,
     &           OLy =    3,
     &           nSx =    1,
     &           nSy =    1,
     &           nPx =    6,
     &           nPy =    4,
     &           Nx  = sNx*nSx*nPx,
     &           Ny  = sNy*nSy*nPy,
     &           Nr  =   56)

C     MAX_OLX :: Set to the maximum overlap region size of any array
C     MAX_OLY    that will be exchanged. Controls the sizing of exch
C                routine buffers.
      INTEGER MAX_OLX
      INTEGER MAX_OLY
      PARAMETER ( MAX_OLX = OLx,
     &            MAX_OLY = OLy )

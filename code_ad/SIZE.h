CBOP
C    !ROUTINE: SIZE.h
C    !INTERFACE:
C    include SIZE.h
C    !DESCRIPTION: \bv
C     *==========================================================*
C     | SIZE.h - canyon_mx ADJOINT (Stage C), MPI 6x4 = 24 ranks.
C     | Same tiling as the forward code_mpi: 252x192x56 decomposed
C     | into 42x48 tiles, nPx=6 nPy=4 (nSx=nSy=1). Stage A/B used a
C     | serial single tile (grdchk verified; that SIZE.h is at git
C     | c2735e2); production needs MPI for the multi-day windowed run.
C     | OLx/OLy=3 (advScheme 33 needs >=3).
C     *==========================================================*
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

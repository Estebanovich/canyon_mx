c     ==================================================================
c     CTRL_SIZE.h  -- canyon_mx ADJOINT
c     ==================================================================
C     Generic control variable array dimensions.
C     Stage A uses 1 x 3-D control (xx_theta); headroom (=3) left for
C     Stage B controls (xx_salt, xx_diffkr). 2-D / time-varying slots
C     (=2) reserved for the Stage B wind-stress controls.

      integer     maxCtrlArr2D
      parameter ( maxCtrlArr2D = 2 )

      integer     maxCtrlArr3D
      parameter ( maxCtrlArr3D = 3 )

      integer     maxCtrlTim2D
      parameter ( maxCtrlTim2D = 2 )

      integer     maxCtrlProc
      parameter ( maxCtrlProc = 1 )

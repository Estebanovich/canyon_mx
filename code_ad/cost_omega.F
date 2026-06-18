#include "COST_OPTIONS.h"

      subroutine cost_omega( bi, bj, myThid )
C     /==========================================================\
C     | subroutine cost_omega                                    |
C     | o up-canyon DEEP tracer transport on the geomorphometric |
C     |   curtain (Phase-5 cost function; in-model analogue of    |
C     |   tools/19_omega_canyon.py).                              |
C     |                                                          |
C     |   omega(t) = sum_{curtain cells w>0} sum_{k: rC(k)<-Zdeep}|
C     |     (cnx*Uc + cny*Vc) * C * w(i,j) * drF(k) * hFacC       |
C     |                                                          |
C     |   Uc,Vc averaged to the cell centre; (cnx,cny)=onshore   |
C     |   unit normal (up-canyon, flux>0 = onshore); w(i,j)=      |
C     |   curtain weight (input_ad/curtain_w.bin via cost_mask_   |
C     |   file, built by tools/21); hFacC drops sub-seabed cells. |
C     |   Accumulated EVERY timestep (called from cost_tile.F)    |
C     |   like cost_tracer -> objf_omega = time-sum of omega.     |
C     |   Differentiable (only +,*: no min/max) for Tapenade.    |
C     \==========================================================/
      IMPLICIT NONE

C     == Global variables ===
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "DYNVARS.h"
#include "GRID.h"
#ifdef ALLOW_COST_OMEGA
# ifdef ALLOW_PTRACERS
#  include "PTRACERS_SIZE.h"
#  include "PTRACERS_PARAMS.h"
#  include "PTRACERS_FIELDS.h"
# endif
#endif
#include "cost.h"

C     == Routine arguments ==
      integer bi, bj
      integer myThid

#ifdef ALLOW_COST_OMEGA
#ifdef ALLOW_PTRACERS
C     == Local variables
      _RL locfc, uc, vc, un
      integer i, j, k
C     onshore unit normal + deep threshold (tools/18, canyon_geometry.txt)
      _RL cnx, cny, zdeep
      parameter ( cnx   = 0.66649 _d 0 )
      parameter ( cny   = 0.74551 _d 0 )
      parameter ( zdeep = 150.    _d 0 )

      locfc = 0. _d 0
      DO k=1,Nr
       IF ( rC(k) .LT. -zdeep ) THEN
        DO j=1,sNy
         DO i=1,sNx
          IF ( cost_omega_w(i,j,bi,bj) .GT. 0. _d 0 ) THEN
           uc = 0.5 _d 0 *( uVel(i,j,k,bi,bj) + uVel(i+1,j,k,bi,bj) )
           vc = 0.5 _d 0 *( vVel(i,j,k,bi,bj) + vVel(i,j+1,k,bi,bj) )
           un = cnx*uc + cny*vc
           locfc = locfc + un * ptracer(i,j,k,bi,bj,1)
     &           * cost_omega_w(i,j,bi,bj) * drF(k)
     &           * hFacC(i,j,k,bi,bj)
          ENDIF
         ENDDO
        ENDDO
       ENDIF
      ENDDO

      objf_omega(bi,bj) = objf_omega(bi,bj) + locfc

#endif /* ALLOW_PTRACERS */
#endif /* ALLOW_COST_OMEGA */

      RETURN
      END

#ifndef COST_OPTIONS_H
#define COST_OPTIONS_H
#include "PACKAGES_CONFIG.h"
#include "CPP_OPTIONS.h"

#ifdef ALLOW_COST

C-- canyon_mx ADJOINT Stage B-4: geomorphometric omega cost
C   (cost_omega.F, custom: up-canyon deep tracer transport on the tilted curtain).
C   Stage B-1 used ALLOW_COST_TRACER (surface tracer integral, still compiled but
C   disabled via mult_tracer=0); Stage A used ALLOW_COST_TEST (verified).
#undef  ALLOW_COST_STATE_FINAL
#undef  ALLOW_COST_VECTOR
#undef  ALLOW_COST_ATLANTIC_HEAT
#undef  ALLOW_COST_ATLANTIC_HEAT_DOMASS
#undef  ALLOW_COST_TEST
#undef  ALLOW_COST_TSQUARED
#undef  ALLOW_COST_DEPTH
#define ALLOW_COST_TRACER
#define ALLOW_COST_OMEGA
#undef  ALLOW_COST_TEMP
#undef  ALLOW_COST_HFLUXM

#endif /* ALLOW_COST */
#endif /* COST_OPTIONS_H */

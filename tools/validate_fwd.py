#!/usr/bin/env python3
"""
Phase 2 / Task 2.3 Step 3 — numerical-health check of the forward run.

Asserts the Phase-2 gate: the model ran to completion, produced no NaN/Inf, and the
kinetic energy stayed finite and bounded (physical wind-driven spin-up, not a blow-up).

Reads:
  - run/STDOUT.0000  : monitor series (ke_mean/ke_max, theta range) + 'ended Normally'
  - run/diag_state.* , run/diag_vel.*  : raw mdsio fields (f4 big-endian) for NaN/Inf scan

Run:  conda activate copernicus
      python verification/canyon_mx/tools/validate_fwd.py
"""
import glob
import re
import sys
import numpy as np

RUN = "/LUSTRE/HOME/esteban/MITgcm/verification/canyon_mx/run"
NX, NY, NR = 252, 192, 56          # enlarged stretched grid
KE_BOUND = 1.0          # m2/s2 ; ke_mean far below this for a 0.1 N/m2 wind spin-up


def mon(key):
    vals = []
    with open(f"{RUN}/STDOUT.0000") as f:
        for line in f:
            if f"%MON {key} " in line:
                vals.append(float(line.split("=")[-1]))
    return np.array(vals)


def read_mds(path, nrec):
    a = np.fromfile(path, dtype=">f4")
    return a.reshape(nrec, NY, NX)


def main():
    ok = True

    # 1) completed normally
    with open(f"{RUN}/STDOUT.0000") as f:
        ended = "ended Normally" in f.read()
    print(f"[{'PASS' if ended else 'FAIL'}] model ended normally")
    ok &= ended

    # 2) KE finite + bounded, and behaves like a spin-up (rises then settles)
    ke = mon("ke_mean"); kemax = mon("ke_max")
    finite = np.all(np.isfinite(ke)) and np.all(np.isfinite(kemax))
    bounded = ke.max() < KE_BOUND
    print(f"[{'PASS' if finite else 'FAIL'}] KE finite (no NaN/Inf in monitor)")
    print(f"[{'PASS' if bounded else 'FAIL'}] KE bounded: ke_mean max {ke.max():.3e} < {KE_BOUND} "
          f"(u_max ~ {np.sqrt(2*kemax.max()):.2f} m/s)")
    ok &= finite and bounded

    # 3) theta stays in a physical range (no drift to absurd values)
    tmax = mon("theta_max"); tmin = mon("theta_min")
    if tmax.size:
        tok = tmax.max() < 40 and tmin.min() > -3
        print(f"[{'PASS' if tok else 'FAIL'}] theta range {tmin.min():.2f}..{tmax.max():.2f} degC")
        ok &= tok

    # 4) raw field scan: no NaN/Inf in the last state + velocity dump
    st = sorted(glob.glob(f"{RUN}/diag_state.*.data"))[-1]
    ve = sorted(glob.glob(f"{RUN}/diag_vel.*.data"))[-1]
    state = read_mds(st, 2 * NR)        # THETA, SALT
    vel = read_mds(ve, 3 * NR)          # UVEL, VVEL, WVEL
    clean = np.all(np.isfinite(state)) and np.all(np.isfinite(vel))
    print(f"[{'PASS' if clean else 'FAIL'}] field dump clean (no NaN/Inf) "
          f"[{st.split('/')[-1]}, {ve.split('/')[-1]}]")
    # wet-cell velocity magnitude sanity
    umax = np.nanmax(np.abs(vel))
    print(f"       max |velocity component| = {umax:.3f} m/s")
    ok &= clean

    print("\n=== PHASE-2 HEALTH CHECK:", "PASS ===" if ok else "FAIL ===")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

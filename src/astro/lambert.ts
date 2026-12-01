/**
 * Universal-Variable Lambert Problem Solver & NASA Earth-Mars Porkchop Plot Engine
 * Author: Lorenzo Cabiddu (https://github.com/lolli06 | https://www.linkedin.com/in/lorenzocabiddu)
 * Copyright (c) 2026 Lorenzo Cabiddu. All Rights Reserved.
 */

import { MU_SUN_KM3_S2, planetState, Vec3 } from './ephemeris';

const MU_EARTH_KM3_S2 = 398_600.4418;
const MU_MARS_KM3_S2 = 42_828.3752;
const R_LEO_KM = 6378.137 + 400; // 400 km Earth parking orbit
const R_LMO_KM = 3389.5 + 400;   // 400 km Mars capture orbit

function norm3(v: Vec3): number {
  return Math.hypot(v[0], v[1], v[2]);
}

function dot3(a: Vec3, b: Vec3): number {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

function cross3(a: Vec3, b: Vec3): Vec3 {
  return [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0]
  ];
}

/** Stumpff functions C(z) and S(z) */
function stumpffC(z: number): number {
  if (z > 1e-6) return (1 - Math.cos(Math.sqrt(z))) / z;
  if (z < -1e-6) return (Math.cosh(Math.sqrt(-z)) - 1) / -z;
  return 0.5 - z / 24 + (z * z) / 720;
}

function stumpffS(z: number): number {
  if (z > 1e-6) {
    const s = Math.sqrt(z);
    return (s - Math.sin(s)) / (s * s * s);
  }
  if (z < -1e-6) {
    const s = Math.sqrt(-z);
    return (Math.sinh(s) - s) / (s * s * s);
  }
  return 1 / 6 - z / 120 + (z * z) / 5040;
}

export interface LambertSolution {
  v1: Vec3;
  v2: Vec3;
  converged: boolean;
}

/**
 * Solves the 3D Universal-Variable Lambert Problem (prograde short/long way)
 * given r1 [km], r2 [km], and time of flight tofSec [s].
 */
export function solveLambert(
  r1: Vec3,
  r2: Vec3,
  tofSec: number,
  mu: number = MU_SUN_KM3_S2
): LambertSolution {
  const r1Mag = norm3(r1);
  const r2Mag = norm3(r2);
  const cosDnu = Math.max(-1, Math.min(1, dot3(r1, r2) / (r1Mag * r2Mag)));
  const crossZ = cross3(r1, r2)[2];

  // Prograde transfer angle deltaNu in (0, 2*pi)
  const dnu = crossZ >= 0 ? Math.acos(cosDnu) : 2 * Math.PI - Math.acos(cosDnu);
  const A = Math.sin(dnu) * Math.sqrt((r1Mag * r2Mag) / Math.max(1e-12, 1 - cosDnu));

  if (Math.abs(A) < 1e-8 || tofSec <= 0) {
    return { v1: [0, 0, 0], v2: [0, 0, 0], converged: false };
  }

  const sqrtMu = Math.sqrt(mu);
  const yOfZ = (z: number) => {
    const C = stumpffC(z);
    const S = stumpffS(z);
    return r1Mag + r2Mag + (A * (z * S - 1)) / Math.sqrt(Math.max(1e-12, C));
  };

  const tofOfZ = (z: number) => {
    const y = yOfZ(z);
    if (y <= 0) return -1;
    const C = stumpffC(z);
    const S = stumpffS(z);
    const chi = Math.sqrt(y / C);
    return (chi * chi * chi * S + A * Math.sqrt(y)) / sqrtMu;
  };

  // Bracket z in (-4*pi^2, 4*pi^2) with bisection for guaranteed global convergence
  let zLo = -4 * Math.PI * Math.PI;
  let zHi = 4 * Math.PI * Math.PI - 0.01;

  // Raise zLo until y(zLo) > 0
  while (yOfZ(zLo) <= 0 && zLo < zHi) {
    zLo += 0.25;
  }

  let z = 0;
  let converged = false;
  for (let iter = 0; iter < 65; iter++) {
    z = 0.5 * (zLo + zHi);
    const tCalc = tofOfZ(z);
    if (tCalc < 0) {
      zLo = z;
      continue;
    }
    const err = tCalc - tofSec;
    if (Math.abs(err) / tofSec < 1e-9) {
      converged = true;
      break;
    }
    if (err < 0) zLo = z;
    else zHi = z;
  }

  const y = yOfZ(z);
  if (y <= 0 || !Number.isFinite(y)) {
    return { v1: [0, 0, 0], v2: [0, 0, 0], converged: false };
  }

  // Lagrange f, g, gDot coefficients
  const f = 1 - y / r1Mag;
  const g = A * Math.sqrt(y / mu);
  const gDot = 1 - y / r2Mag;

  if (Math.abs(g) < 1e-10) {
    return { v1: [0, 0, 0], v2: [0, 0, 0], converged: false };
  }

  const v1: Vec3 = [
    (r2[0] - f * r1[0]) / g,
    (r2[1] - f * r1[1]) / g,
    (r2[2] - f * r1[2]) / g
  ];
  const v2: Vec3 = [
    (gDot * r2[0] - r1[0]) / g,
    (gDot * r2[1] - r1[1]) / g,
    (gDot * r2[2] - r1[2]) / g
  ];

  return { v1, v2, converged };
}

/**
 * Propagates a heliocentric Keplerian orbit via RK4 for sampling the 3D transfer arc
 * and verifying Lambert boundary condition accuracy.
 */
export function propagateHeliocentricRk4(
  r0: Vec3,
  v0: Vec3,
  tofSec: number,
  steps: number = 120,
  mu: number = MU_SUN_KM3_S2
): { positions: Vec3[]; finalR: Vec3 } {
  const dt = tofSec / steps;
  const positions: Vec3[] = [[...r0]];
  let s = [r0[0], r0[1], r0[2], v0[0], v0[1], v0[2]];

  const deriv = (st: number[]) => {
    const r2 = st[0] * st[0] + st[1] * st[1] + st[2] * st[2];
    const invR3 = -mu / (r2 * Math.sqrt(r2));
    return [st[3], st[4], st[5], st[0] * invR3, st[1] * invR3, st[2] * invR3];
  };

  for (let i = 0; i < steps; i++) {
    const k1 = deriv(s);
    const k2 = deriv(s.map((v, j) => v + 0.5 * dt * k1[j]));
    const k3 = deriv(s.map((v, j) => v + 0.5 * dt * k2[j]));
    const k4 = deriv(s.map((v, j) => v + dt * k3[j]));
    s = s.map((v, j) => v + (dt / 6) * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]));
    positions.push([s[0], s[1], s[2]]);
  }

  return { positions, finalR: [s[0], s[1], s[2]] };
}

export interface MarsTransferMetrics {
  launchJd: number;
  arrivalJd: number;
  tofDays: number;
  c3Km2S2: number;
  vInfDepKmS: number;
  vInfArrKmS: number;
  tmiDeltaVKmS: number;
  moiDeltaVKmS: number;
  totalDeltaVKmS: number;
  r1: Vec3;
  r2: Vec3;
  v1: Vec3;
  v2: Vec3;
  converged: boolean;
}

/**
 * Computes full Earth (400 km LEO) -> Mars (400 km LMO) transfer metrics for a given
 * Launch Julian Date and Time of Flight [days].
 */
export function evaluateMarsTransfer(
  launchJd: number,
  tofDays: number
): MarsTransferMetrics {
  const arrivalJd = launchJd + tofDays;
  const earth = planetState('earth', launchJd);
  const mars = planetState('mars', arrivalJd);
  const sol = solveLambert(earth.r, mars.r, tofDays * 86400);

  const vInfDepKmS = Math.hypot(
    sol.v1[0] - earth.v[0],
    sol.v1[1] - earth.v[1],
    sol.v1[2] - earth.v[2]
  );
  const vInfArrKmS = Math.hypot(
    sol.v2[0] - mars.v[0],
    sol.v2[1] - mars.v[1],
    sol.v2[2] - mars.v[2]
  );
  const c3Km2S2 = vInfDepKmS * vInfDepKmS;

  // Hyperbolic departure from 400 km LEO & capture into 400 km LMO
  const vCircLeo = Math.sqrt(MU_EARTH_KM3_S2 / R_LEO_KM);
  const vPeriDep = Math.sqrt(vInfDepKmS * vInfDepKmS + (2 * MU_EARTH_KM3_S2) / R_LEO_KM);
  const tmiDeltaVKmS = vPeriDep - vCircLeo;

  const vCircLmo = Math.sqrt(MU_MARS_KM3_S2 / R_LMO_KM);
  const vPeriArr = Math.sqrt(vInfArrKmS * vInfArrKmS + (2 * MU_MARS_KM3_S2) / R_LMO_KM);
  const moiDeltaVKmS = vPeriArr - vCircLmo;

  return {
    launchJd,
    arrivalJd,
    tofDays,
    c3Km2S2,
    vInfDepKmS,
    vInfArrKmS,
    tmiDeltaVKmS,
    moiDeltaVKmS,
    totalDeltaVKmS: tmiDeltaVKmS + moiDeltaVKmS,
    r1: earth.r,
    r2: mars.r,
    v1: sol.v1,
    v2: sol.v2,
    converged: sol.converged
  };
}

export interface PorkchopGrid {
  launchJds: number[];
  tofDays: number[];
  /** totalDeltaVKmS[row (tof)][col (launch)] */
  totalDvGrid: number[][];
  c3Grid: number[][];
  bestLaunchIdx: number;
  bestTofIdx: number;
  bestMetrics: MarsTransferMetrics;
}

/**
 * Generates a 2D NASA Porkchop Plot grid for a given launch window.
 */
export function computePorkchopGrid(
  startLaunchJd: number,
  launchSpanDays: number,
  minTofDays: number,
  maxTofDays: number,
  cols: number = 52,
  rows: number = 42
): PorkchopGrid {
  const launchJds: number[] = [];
  const tofDays: number[] = [];
  for (let c = 0; c < cols; c++) {
    launchJds.push(startLaunchJd + (c / (cols - 1)) * launchSpanDays);
  }
  for (let r = 0; r < rows; r++) {
    tofDays.push(minTofDays + (r / (rows - 1)) * (maxTofDays - minTofDays));
  }

  const totalDvGrid: number[][] = [];
  const c3Grid: number[][] = [];
  let bestDv = Infinity;
  let bestLaunchIdx = 0;
  let bestTofIdx = 0;
  let bestMetrics!: MarsTransferMetrics;

  for (let r = 0; r < rows; r++) {
    const dvRow: number[] = [];
    const c3Row: number[] = [];
    for (let c = 0; c < cols; c++) {
      const m = evaluateMarsTransfer(launchJds[c], tofDays[r]);
      const dv = m.converged && Number.isFinite(m.totalDeltaVKmS) ? m.totalDeltaVKmS : 99;
      dvRow.push(dv);
      c3Row.push(m.converged ? m.c3Km2S2 : 999);
      if (dv < bestDv) {
        bestDv = dv;
        bestLaunchIdx = c;
        bestTofIdx = r;
        bestMetrics = m;
      }
    }
    totalDvGrid.push(dvRow);
    c3Grid.push(c3Row);
  }

  return {
    launchJds,
    tofDays,
    totalDvGrid,
    c3Grid,
    bestLaunchIdx,
    bestTofIdx,
    bestMetrics
  };
}

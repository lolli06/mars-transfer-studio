/**
 * NASA JPL J2000 Mean Orbital Elements & Heliocentric Ephemeris (Earth & Mars)
 * Author: Lorenzo Cabiddu (https://github.com/lolli06 | https://www.linkedin.com/in/lorenzocabiddu)
 * Copyright (c) 2026 Lorenzo Cabiddu. All Rights Reserved.
 */

export const MU_SUN_KM3_S2 = 1.32712440018e11;
export const AU_KM = 149_597_870.7;
const DEG2RAD = Math.PI / 180;

export type Vec3 = [number, number, number];

export interface HeliocentricState {
  r: Vec3; // [km]
  v: Vec3; // [km/s]
}

interface JplElements {
  a0: number; aDot: number;       // AU, AU/century
  e0: number; eDot: number;
  i0: number; iDot: number;       // deg, deg/century
  L0: number; LDot: number;       // mean longitude [deg]
  wBar0: number; wBarDot: number; // longitude of perihelion [deg]
  O0: number; ODot: number;       // longitude of ascending node [deg]
}

// NASA JPL Standish (1992) Table 1 (1800 AD - 2050 AD)
const PLANETS: Record<'earth' | 'mars', JplElements> = {
  earth: {
    a0: 1.00000261, aDot: 0.00000562,
    e0: 0.01671123, eDot: -0.00004392,
    i0: -0.00001531, iDot: -0.01294668,
    L0: 100.46457166, LDot: 35999.37244981,
    wBar0: 102.93768193, wBarDot: 0.32327364,
    O0: 0.0, ODot: 0.0
  },
  mars: {
    a0: 1.52371034, aDot: 0.00001847,
    e0: 0.09339410, eDot: 0.00007882,
    i0: 1.84969142, iDot: -0.00813131,
    L0: -4.55343205, LDot: 19140.30268499,
    wBar0: -23.94362959, wBarDot: 0.44441088,
    O0: 49.55953891, ODot: -0.29257343
  }
};

/** Converts UTC Date (or ms timestamp) to Julian Date */
export function dateToJd(date: Date): number {
  return date.getTime() / 86_400_000 + 2_440_587.5;
}

export function jdToDate(jd: number): Date {
  return new Date((jd - 2_440_587.5) * 86_400_000);
}

export function formatDateIso(jd: number): string {
  return jdToDate(jd).toISOString().slice(0, 10);
}

/**
 * Computes heliocentric ecliptic J2000 position [km] and velocity [km/s]
 * for Earth or Mars at Julian Date `jd`.
 */
export function planetState(planet: 'earth' | 'mars', jd: number): HeliocentricState {
  const T = (jd - 2451545.0) / 36525.0; // Julian centuries past J2000
  const el = PLANETS[planet];

  const aKm = (el.a0 + el.aDot * T) * AU_KM;
  const e = el.e0 + el.eDot * T;
  const inc = (el.i0 + el.iDot * T) * DEG2RAD;
  const L = el.L0 + el.LDot * T;
  const wBar = el.wBar0 + el.wBarDot * T;
  const O = (el.O0 + el.ODot * T) * DEG2RAD;
  const w = (wBar - (el.O0 + el.ODot * T)) * DEG2RAD;

  // Mean anomaly wrapped to [-pi, pi]
  let M = ((L - wBar) % 360) * DEG2RAD;
  if (M > Math.PI) M -= 2 * Math.PI;
  if (M < -Math.PI) M += 2 * Math.PI;

  // Solve Kepler's equation M = E - e*sin(E)
  let E = M;
  for (let i = 0; i < 12; i++) {
    const f = E - e * Math.sin(E) - M;
    const df = 1 - e * Math.cos(E);
    const d = f / df;
    E -= d;
    if (Math.abs(d) < 1e-12) break;
  }

  const cosE = Math.cos(E);
  const sinE = Math.sin(E);
  const sqrtOneMinusE2 = Math.sqrt(1 - e * e);
  const rMag = aKm * (1 - e * cosE);

  const xP = aKm * (cosE - e);
  const yP = aKm * sqrtOneMinusE2 * sinE;
  const vFac = Math.sqrt(MU_SUN_KM3_S2 * aKm) / rMag;
  const vxP = -vFac * sinE;
  const vyP = vFac * sqrtOneMinusE2 * cosE;

  const cO = Math.cos(O), sO = Math.sin(O);
  const cW = Math.cos(w), sW = Math.sin(w);
  const cI = Math.cos(inc), sI = Math.sin(inc);

  const r11 = cO * cW - sO * sW * cI;
  const r12 = -cO * sW - sO * cW * cI;
  const r21 = sO * cW + cO * sW * cI;
  const r22 = -sO * sW + cO * cW * cI;
  const r31 = sW * sI;
  const r32 = cW * sI;

  return {
    r: [r11 * xP + r12 * yP, r21 * xP + r22 * yP, r31 * xP + r32 * yP],
    v: [r11 * vxP + r12 * vyP, r21 * vxP + r22 * vyP, r31 * vxP + r32 * vyP]
  };
}

import { describe, expect, it } from 'vitest';
import { AU_KM, dateToJd, planetState } from './ephemeris';
import {
  computePorkchopGrid,
  evaluateMarsTransfer,
  propagateHeliocentricRk4
} from './lambert';

describe('MarsTransfer Studio — JPL J2000 Ephemeris & Universal-Variable Lambert Solver', () => {
  it('computes realistic J2000 heliocentric distances for Earth (~1.0 AU) and Mars (~1.52 AU)', () => {
    const jd = dateToJd(new Date('2026-11-01T00:00:00Z'));
    const earth = planetState('earth', jd);
    const mars = planetState('mars', jd);

    const rEarthAu = Math.hypot(earth.r[0], earth.r[1], earth.r[2]) / AU_KM;
    const rMarsAu = Math.hypot(mars.r[0], mars.r[1], mars.r[2]) / AU_KM;

    expect(rEarthAu).toBeGreaterThan(0.98);
    expect(rEarthAu).toBeLessThan(1.02);
    expect(rMarsAu).toBeGreaterThan(1.38);
    expect(rMarsAu).toBeLessThan(1.67);
  });

  it('Lambert solver hits Mars arrival position within 200 km over >200 million km heliocentric transfer', () => {
    const launchJd = dateToJd(new Date('2026-11-05T00:00:00Z'));
    const tofDays = 260;
    const m = evaluateMarsTransfer(launchJd, tofDays);

    expect(m.converged).toBe(true);
    const prop = propagateHeliocentricRk4(m.r1, m.v1, tofDays * 86400, 400);
    const missKm = Math.hypot(
      prop.finalR[0] - m.r2[0],
      prop.finalR[1] - m.r2[1],
      prop.finalR[2] - m.r2[2]
    );
    expect(missKm).toBeLessThan(200);
  });

  it('finds an optimal 2026-2027 Earth-Mars Porkchop window with NASA-grade C3 < 16 km^2/s^2 and Total dV < 6.6 km/s', () => {
    const startJd = dateToJd(new Date('2026-08-15T00:00:00Z'));
    const grid = computePorkchopGrid(startJd, 150, 140, 380, 30, 24);

    expect(grid.bestMetrics.converged).toBe(true);
    expect(grid.bestMetrics.c3Km2S2).toBeLessThan(16);
    expect(grid.bestMetrics.totalDeltaVKmS).toBeLessThan(6.6);
  });
});

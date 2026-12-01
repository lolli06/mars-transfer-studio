# MarsTransfer Studio — Universal-Variable Lambert Solver & NASA Porkchop Plot

**Author:** Lorenzo Cabiddu ([GitHub](https://github.com/lolli06) · [LinkedIn](https://www.linkedin.com/in/lorenzocabiddu))

Interactive 3D Earth–Mars interplanetary mission design studio built in TypeScript + Three.js:
- **NASA JPL J2000 Ephemeris (`src/astro/ephemeris.ts`):** Mean orbital elements & secular rates for Earth and Mars.
- **Universal-Variable Lambert Solver (`src/astro/lambert.ts`):** Stumpff functions $C(z), S(z)$ with globally convergent bisection, computing $C_3$, TMI $\Delta v$ (400 km LEO), MOI $\Delta v$ (400 km LMO), and 3D RK4 heliocentric trajectory arcs.
- **Interactive NASA Porkchop Plot (`src/main.ts`):** Click any `(Launch Date, Time of Flight)` pixel across the 2026–2027 and 2028–2029 synodic windows to visualize the exact 3D transfer orbit.

```bash
npm test
npm run build
npm run dev
```

**Copyright © 2026 Lorenzo Cabiddu. All Rights Reserved.** See [`LICENSE`](LICENSE).

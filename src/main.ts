import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { AU_KM, dateToJd, formatDateIso, planetState, Vec3 } from './astro/ephemeris';
import {
  computePorkchopGrid,
  evaluateMarsTransfer,
  MarsTransferMetrics,
  PorkchopGrid,
  propagateHeliocentricRk4
} from './astro/lambert';

const AU_TO_SCENE = 6.5;
const kmToThree = (p: Vec3) =>
  new THREE.Vector3(
    (p[0] / AU_KM) * AU_TO_SCENE,
    (p[2] / AU_KM) * AU_TO_SCENE,
    (-p[1] / AU_KM) * AU_TO_SCENE
  );

// 1. Setup 3D Heliocentric Scene
const container = document.getElementById('canvas-container') as HTMLElement;
const renderer = new THREE.WebGLRenderer({ antialias: true, powerPreference: 'high-performance' });
renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
renderer.setSize(container.clientWidth, container.clientHeight);
container.appendChild(renderer.domElement);

const scene = new THREE.Scene();
scene.background = new THREE.Color(0x040814);

const camera = new THREE.PerspectiveCamera(45, container.clientWidth / Math.max(1, container.clientHeight), 0.1, 200);
camera.position.set(0, 18, 17);

const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
controls.minDistance = 6;
controls.maxDistance = 48;

scene.add(new THREE.AmbientLight(0x475569, 1.4));
scene.add(new THREE.PointLight(0xfffbeb, 3.0, 80));

// Sun
const sunMesh = new THREE.Mesh(
  new THREE.SphereGeometry(0.68, 32, 24),
  new THREE.MeshBasicMaterial({ color: 0xfde047 })
);
scene.add(sunMesh);
const sunGlow = new THREE.Mesh(
  new THREE.SphereGeometry(1.05, 24, 18),
  new THREE.MeshBasicMaterial({ color: 0xf59e0b, transparent: true, opacity: 0.22 })
);
scene.add(sunGlow);

// Subtle ecliptic polar grid
scene.add(new THREE.PolarGridHelper(12, 12, 6, 64, 0x0f2544, 0x0b1930));

// Draw static Earth & Mars full orbit rings
function addPlanetOrbit(planet: 'earth' | 'mars', periodDays: number, color: number): void {
  const jd0 = dateToJd(new Date('2026-07-01T00:00:00Z'));
  const pts: THREE.Vector3[] = [];
  for (let i = 0; i <= 180; i++) {
    const st = planetState(planet, jd0 + (i / 180) * periodDays);
    pts.push(kmToThree(st.r));
  }
  const geom = new THREE.BufferGeometry().setFromPoints(pts);
  scene.add(new THREE.Line(geom, new THREE.LineBasicMaterial({ color, transparent: true, opacity: 0.45 })));
}
addPlanetOrbit('earth', 365.256, 0x38bdf8);
addPlanetOrbit('mars', 686.98, 0xf97316);

// Dynamic markers
const earthDepMesh = new THREE.Mesh(new THREE.SphereGeometry(0.28, 20, 16), new THREE.MeshBasicMaterial({ color: 0x38bdf8 }));
const marsArrMesh = new THREE.Mesh(new THREE.SphereGeometry(0.24, 20, 16), new THREE.MeshBasicMaterial({ color: 0xf97316 }));
const craftMesh = new THREE.Mesh(new THREE.OctahedronGeometry(0.18, 1), new THREE.MeshBasicMaterial({ color: 0x34d399 }));
scene.add(earthDepMesh, marsArrMesh, craftMesh);

let transferLine: THREE.Line | null = null;
let transferPositions: THREE.Vector3[] = [];

// 2. Porkchop Plot Windows
const WINDOWS: Record<'2026' | '2028', { label: string; startIso: string; spanDays: number }> = {
  '2026': { label: 'FINESTRA 2026–2027', startIso: '2026-08-15T00:00:00Z', spanDays: 150 },
  '2028': { label: 'FINESTRA 2028–2029', startIso: '2028-10-01T00:00:00Z', spanDays: 150 }
};

let activeWindow: '2026' | '2028' = '2026';
let activeGrid: PorkchopGrid = computePorkchopGrid(
  dateToJd(new Date(WINDOWS['2026'].startIso)),
  WINDOWS['2026'].spanDays,
  140,
  380
);
let selCol = activeGrid.bestLaunchIdx;
let selRow = activeGrid.bestTofIdx;

const porkCanvas = document.getElementById('porkchop-canvas') as HTMLCanvasElement;

function dvToColor(dv: number): string {
  // NASA-style thermal colormap: emerald/cyan (<= 6.2) -> gold (7.5) -> orange/red (10+) -> deep navy (>12)
  if (dv > 13) return '#081226';
  const t = Math.max(0, Math.min(1, (dv - 5.4) / 6.0));
  if (t < 0.25) return '#10b981';
  if (t < 0.45) return '#22d3ee';
  if (t < 0.65) return '#fbbf24';
  if (t < 0.85) return '#f97316';
  return '#dc2626';
}

function renderPorkchop(): void {
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = porkCanvas.clientWidth || 360;
  const h = porkCanvas.clientHeight || 240;
  if (porkCanvas.width !== w * dpr || porkCanvas.height !== h * dpr) {
    porkCanvas.width = w * dpr;
    porkCanvas.height = h * dpr;
  }
  const ctx = porkCanvas.getContext('2d')!;
  ctx.save();
  ctx.scale(dpr, dpr);

  const rows = activeGrid.tofDays.length;
  const cols = activeGrid.launchJds.length;
  const cellW = w / cols;
  const cellH = h / rows;

  for (let r = 0; r < rows; r++) {
    for (let c = 0; c < cols; c++) {
      ctx.fillStyle = dvToColor(activeGrid.totalDvGrid[r][c]);
      // Row 0 (min TOF) at bottom
      ctx.fillRect(c * cellW, h - (r + 1) * cellH, Math.ceil(cellW), Math.ceil(cellH));
    }
  }

  // Highlight global optimum star
  const optX = (activeGrid.bestLaunchIdx + 0.5) * cellW;
  const optY = h - (activeGrid.bestTofIdx + 0.5) * cellH;
  ctx.strokeStyle = '#ffffff';
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.arc(optX, optY, 5, 0, Math.PI * 2);
  ctx.stroke();

  // Highlight currently selected crosshair
  const sx = (selCol + 0.5) * cellW;
  const sy = h - (selRow + 0.5) * cellH;
  ctx.strokeStyle = '#ffffff';
  ctx.lineWidth = 1.2;
  ctx.beginPath();
  ctx.moveTo(sx - 8, sy); ctx.lineTo(sx + 8, sy);
  ctx.moveTo(sx, sy - 8); ctx.lineTo(sx, sy + 8);
  ctx.stroke();

  ctx.restore();
}

function updateSelectedTransfer(m: MarsTransferMetrics): void {
  document.getElementById('badge-window')!.textContent = WINDOWS[activeWindow].label;
  document.getElementById('badge-c3')!.textContent = `C₃: ${m.c3Km2S2.toFixed(2)} km²/s²`;
  document.getElementById('badge-dv')!.textContent = `ΔV TOTALE: ${m.totalDeltaVKmS.toFixed(2)} km/s`;

  document.getElementById('hud-launch')!.textContent = formatDateIso(m.launchJd);
  document.getElementById('hud-arrival')!.textContent = formatDateIso(m.arrivalJd);
  document.getElementById('hud-tof')!.textContent = `${Math.round(m.tofDays)} gg`;
  document.getElementById('hud-vinf')!.textContent = `${m.vInfDepKmS.toFixed(2)} / ${m.vInfArrKmS.toFixed(2)} km/s`;

  document.getElementById('k-c3')!.textContent = `${m.c3Km2S2.toFixed(2)} km²/s²`;
  document.getElementById('k-total')!.textContent = `${m.totalDeltaVKmS.toFixed(2)} km/s`;
  document.getElementById('k-tmi')!.textContent = `${m.tmiDeltaVKmS.toFixed(2)} km/s`;
  document.getElementById('k-moi')!.textContent = `${m.moiDeltaVKmS.toFixed(2)} km/s`;

  earthDepMesh.position.copy(kmToThree(m.r1));
  marsArrMesh.position.copy(kmToThree(m.r2));

  const prop = propagateHeliocentricRk4(m.r1, m.v1, m.tofDays * 86400, 120);
  transferPositions = prop.positions.map(kmToThree);

  if (transferLine) {
    scene.remove(transferLine);
    transferLine.geometry.dispose();
  }
  transferLine = new THREE.Line(
    new THREE.BufferGeometry().setFromPoints(transferPositions),
    new THREE.LineBasicMaterial({ color: 0x34d399 })
  );
  scene.add(transferLine);
  renderPorkchop();
}

function loadWindow(win: '2026' | '2028'): void {
  activeWindow = win;
  document.querySelectorAll<HTMLButtonElement>('.win-btn').forEach((b) =>
    b.classList.toggle('active', b.dataset.win === win)
  );
  activeGrid = computePorkchopGrid(
    dateToJd(new Date(WINDOWS[win].startIso)),
    WINDOWS[win].spanDays,
    140,
    380
  );
  selCol = activeGrid.bestLaunchIdx;
  selRow = activeGrid.bestTofIdx;
  updateSelectedTransfer(activeGrid.bestMetrics);
}

// Wire UI
document.querySelectorAll<HTMLButtonElement>('.win-btn').forEach((b) => {
  b.addEventListener('click', () => loadWindow(b.dataset.win as '2026' | '2028'));
});

document.getElementById('btn-optimal')!.addEventListener('click', () => {
  selCol = activeGrid.bestLaunchIdx;
  selRow = activeGrid.bestTofIdx;
  updateSelectedTransfer(activeGrid.bestMetrics);
});

porkCanvas.addEventListener('click', (e) => {
  const rect = porkCanvas.getBoundingClientRect();
  const u = Math.max(0, Math.min(0.999, (e.clientX - rect.left) / rect.width));
  const v = Math.max(0, Math.min(0.999, 1 - (e.clientY - rect.top) / rect.height));
  selCol = Math.floor(u * activeGrid.launchJds.length);
  selRow = Math.floor(v * activeGrid.tofDays.length);
  const m = evaluateMarsTransfer(activeGrid.launchJds[selCol], activeGrid.tofDays[selRow]);
  if (m.converged) updateSelectedTransfer(m);
});

new ResizeObserver(() => {
  camera.aspect = container.clientWidth / Math.max(1, container.clientHeight);
  camera.updateProjectionMatrix();
  renderer.setSize(container.clientWidth, container.clientHeight);
  renderPorkchop();
}).observe(container);

loadWindow('2026');

let uAnim = 0;
function animate(): void {
  requestAnimationFrame(animate);
  uAnim = (uAnim + 0.004) % 1;
  if (transferPositions.length > 1) {
    const idx = Math.floor(uAnim * (transferPositions.length - 1));
    craftMesh.position.copy(transferPositions[idx]);
  }
  controls.update();
  renderer.render(scene, camera);
}
animate();

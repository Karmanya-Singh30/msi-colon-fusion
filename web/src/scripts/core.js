// 3D core sample: one disc per ladder rung. Disc radius = AUROC above chance; colour = kind.
// Geometry carries the same numbers as the ladder chart (imported from results.js).
import * as THREE from 'three';
import { ladder } from '../data/results.js';

const COLORS = { leak: 0xd9532b, honest: 0x3b5fc0, strict: 0x3f8a5c, proxy: 0x8fc4a2, forbidden: 0xd1a53a, single: 0xd1a53a };

export function mountCore(canvas, { onPick } = {}) {
  let renderer;
  try { renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true }); } catch { canvas.parentElement.hidden = true; return null; }
  const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(32, 1, 0.1, 100);
  camera.position.set(0, 0.8, 13);
  scene.add(new THREE.HemisphereLight(0xffffff, 0x8899aa, 1.7));
  const sun = new THREE.DirectionalLight(0xffffff, 2.2); sun.position.set(3, 5, 4); scene.add(sun);

  const core = new THREE.Group(); scene.add(core);
  const H = 0.5, n = ladder.length, total = n * H;
  const meshes = ladder.map((r, i) => {
    const radius = 0.4 + (r.est - 0.5) * 3.6;
    const mat = new THREE.MeshStandardMaterial({ color: COLORS[r.kind], roughness: 0.75, metalness: 0.05, flatShading: true, transparent: true, opacity: r.posthoc ? 0.72 : 1 });
    const m = new THREE.Mesh(new THREE.CylinderGeometry(radius, radius, H * 0.92, 40, 1), mat);
    m.position.y = total / 2 - H * (i + 0.5);
    m.userData = { i, kind: r.kind, base: COLORS[r.kind] };
    const edge = new THREE.LineSegments(new THREE.EdgesGeometry(m.geometry, 30), new THREE.LineBasicMaterial({ color: 0x14202b }));
    m.add(edge); core.add(m); return m;
  });
  const rod = new THREE.Mesh(new THREE.CylinderGeometry(0.05, 0.05, total + 1, 12), new THREE.MeshStandardMaterial({ color: 0x14202b }));
  core.add(rod);
  core.rotation.x = 0.18;

  function size() {
    const { clientWidth: w, clientHeight: h } = canvas.parentElement;
    renderer.setPixelRatio(Math.min(devicePixelRatio, 2)); renderer.setSize(w, h, false);
    camera.aspect = w / h; camera.updateProjectionMatrix();
  }
  new ResizeObserver(size).observe(canvas.parentElement); size();

  let sel = -1, filter = null, drag = null, spin = 0, scrollY = 0;
  const ray = new THREE.Raycaster(), ptr = new THREE.Vector2();
  const hit = (e) => {
    const r = canvas.getBoundingClientRect();
    ptr.set(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1);
    ray.setFromCamera(ptr, camera);
    const h = ray.intersectObjects(meshes, false)[0];
    return h ? h.object.userData.i : -1;
  };
  function paint() {
    meshes.forEach((m, i) => {
      const k = m.userData.kind, on = (filter === null || k === filter || (filter === 'strict' && k === 'proxy') || (filter === 'forbidden' && k === 'single')) ? 1 : 0.15;
      m.material.opacity = (ladder[i].posthoc ? 0.72 : 1) * on;
      m.material.emissive.setHex(i === sel ? 0x553322 : 0x000000);
    });
  }
  canvas.addEventListener('pointermove', (e) => {
    if (drag) { spin += (e.clientX - drag) * 0.01; drag = e.clientX; return; }
    const i = hit(e); if (i !== sel) { sel = i; paint(); onPick?.(i, false); canvas.style.cursor = i >= 0 ? 'pointer' : 'grab'; }
  });
  canvas.addEventListener('pointerdown', (e) => { drag = e.clientX; canvas.setPointerCapture(e.pointerId); canvas.style.cursor = 'grabbing'; });
  canvas.addEventListener('pointerup', (e) => { const moved = Math.abs(e.clientX - drag) > 4; drag = null; if (!moved) { const i = hit(e); onPick?.(i, true); } });
  addEventListener('scroll', () => { scrollY = window.scrollY; }, { passive: true });

  let t0 = performance.now(), visible = true;
  new IntersectionObserver(([e]) => { visible = e.isIntersecting; }).observe(canvas);
  function frame(t) {
    requestAnimationFrame(frame);
    if (!visible) return;
    const dt = (t - t0) / 1000; t0 = t;
    if (!reduce && drag === null) spin += dt * 0.35;
    core.rotation.y = spin + (reduce ? 0 : scrollY * 0.0025);
    core.rotation.x = 0.18 + (reduce ? 0 : Math.min(scrollY, 1200) * 0.0002);
    renderer.render(scene, camera);
  }
  paint(); requestAnimationFrame(frame);
  return { select(i) { sel = i; paint(); }, setFilter(k) { filter = k; paint(); } };
}

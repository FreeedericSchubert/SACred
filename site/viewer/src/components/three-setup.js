// Shared three.js stage for the 3D views (structure, Brillouin zone): physically based lighting from a small studio
// environment, filmic tone mapping, depth fog in the panel colour, orbit controls with gentle auto-rotation,
// and the actions behind the view toolbar (reset, rotate, PNG).
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { RoomEnvironment } from 'three/examples/jsm/environments/RoomEnvironment.js';

const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();

export function createStage(el, { fov = 35, near = 0.1, far = 1000, rotateSpeed = 0.6, fog = true } = {}) {
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  // Khronos PBR Neutral: keeps the element colours (ACES washes light colours out to white)
  renderer.toneMapping = THREE.NeutralToneMapping;
  renderer.toneMappingExposure = 0.95;
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  el.appendChild(renderer.domElement);

  const scene = new THREE.Scene();
  const pmrem = new THREE.PMREMGenerator(renderer);
  const room = new RoomEnvironment();
  scene.environment = pmrem.fromScene(room, 0.04).texture;
  scene.environmentIntensity = 0.55;
  room.dispose?.();
  pmrem.dispose();
  // depth cue: far atoms fade into the panel colour (the canvas is transparent over the panel)
  if (fog) scene.fog = new THREE.Fog(new THREE.Color(css('--panel') || '#121722'), 10, 60);

  const camera = new THREE.PerspectiveCamera(fov, 1, near, far);
  const key = new THREE.DirectionalLight(0xffffff, 1.3);
  key.position.set(4, 7, 9);
  camera.add(key);
  const rim = new THREE.DirectionalLight(0xbfd7ff, 0.6);
  rim.position.set(-6, -2, -4);
  camera.add(rim);
  scene.add(camera);

  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.dampingFactor = 0.08;
  controls.autoRotate = !window.matchMedia?.('(prefers-reduced-motion: reduce)').matches;
  controls.autoRotateSpeed = rotateSpeed;
  const listeners = new Set();
  controls.addEventListener('start', () => {
    controls.enableDamping = true;
    if (controls.autoRotate) { controls.autoRotate = false; listeners.forEach((f) => f(false)); }
  });

  const resize = () => {
    const { clientWidth: w, clientHeight: h } = el;
    renderer.setSize(w, h, false);
    camera.aspect = w / Math.max(h, 1);
    camera.updateProjectionMatrix();
  };
  const ro = new ResizeObserver(resize);
  ro.observe(el);
  resize();

  // render only while something moves (damping, rotation) or after a change, only while visible, at most ~30 fps
  // when rotating on its own; if frames are slow (software WebGL, an old laptop) the rotation stops by itself
  let raf = 0, dirty = true, visible = true, last = 0, slow = 0;
  const io = new IntersectionObserver(([e]) => { visible = e.isIntersecting; dirty = true; });
  io.observe(el);
  const loop = (now) => {
    raf = requestAnimationFrame(loop);
    if (!visible || document.hidden) return;
    const moved = controls.update();
    const spinning = controls.autoRotate && now - last > 33;
    if (moved || dirty || spinning) {
      // GPU work shows up as late frames, not as time spent in render(): watch the gap between rendered frames
      if (controls.autoRotate && last) {
        slow = now - last > 90 ? slow + 1 : Math.max(0, slow - 1);
        // too slow to animate: stop, without the damping tail (≈150 more frames that would each take as long)
        if (slow > 2) { controls.autoRotate = false; controls.enableDamping = false; listeners.forEach((f) => f(false)); slow = 0; }
      }
      renderer.render(scene, camera);
      dirty = false; last = now;
    }
  };
  raf = requestAnimationFrame(loop);
  controls.addEventListener('change', () => { dirty = true; });

  let home = null;   // camera position and target of the last framing, for "reset view"
  const stage = {
    renderer, scene, camera, controls,
    invalidate: () => { dirty = true; },
    frame(position, target = [0, 0, 0]) {
      camera.position.set(...position);
      controls.target.set(...target);
      controls.update();
      home = { position, target };
      dirty = true;
    },
    reset() { if (home) stage.frame(home.position, home.target); },
    setRotate(on) { controls.autoRotate = on; listeners.forEach((f) => f(on)); dirty = true; },
    onRotate(f) { listeners.add(f); return () => listeners.delete(f); },
    setFogRange(nearD, farD) { if (scene.fog) { scene.fog.near = nearD; scene.fog.far = farD; dirty = true; } },
    /** PNG of the current view on the panel colour (the canvas itself is transparent). */
    snapshot(name = 'view.png') {
      renderer.render(scene, camera);
      const src = renderer.domElement;
      const out = document.createElement('canvas');
      out.width = src.width; out.height = src.height;
      const g = out.getContext('2d');
      g.fillStyle = css('--panel') || '#121722';
      g.fillRect(0, 0, out.width, out.height);
      g.drawImage(src, 0, 0);
      out.toBlob((blob) => {
        const a = Object.assign(document.createElement('a'), { href: URL.createObjectURL(blob), download: name });
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 1000);
      }, 'image/png');
    },
    dispose() {
      cancelAnimationFrame(raf);
      ro.disconnect();
      io.disconnect();
      controls.dispose();
      scene.environment?.dispose();
      renderer.dispose();
      el.removeChild(renderer.domElement);
    },
  };
  return stage;
}

/** Dispose of everything in a group except the listed children. */
export function clearGroup(group, keep = []) {
  for (const o of [...group.children]) {
    if (keep.includes(o)) continue;
    group.remove(o);
    o.traverse?.((x) => { x.geometry?.dispose(); (Array.isArray(x.material) ? x.material : [x.material]).forEach((m) => { m?.map?.dispose(); m?.dispose?.(); }); });
  }
}

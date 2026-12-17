// Test groups shared by the tuning and stress harnesses (copied from workbench_tune.html).
import * as C from '../site/workbench/core.js';
const N = C.N;
const SETS = ['brass_512_correlative','brass_aligned','brass_shifted','mixed_formats_sizes','no_quadrants','noisy','polymer_low_contrast','zn_map_large_shift'];
async function readEntry(name, data) {
  const ext = name.toLowerCase().split('.').pop();
  if (ext === 'npy') return C.parseNpy(data.buffer.slice(data.byteOffset, data.byteOffset + data.byteLength));
  if (ext === 'tif' || ext === 'tiff') return C.parseTiff(data.buffer.slice(data.byteOffset, data.byteOffset + data.byteLength));
  if (ext === 'csv' || ext === 'txt') return C.parseCsv(new TextDecoder().decode(data));
  const bmp = await createImageBitmap(new Blob([data]));
  const cv = new OffscreenCanvas(bmp.width, bmp.height), ctx = cv.getContext('2d'); ctx.drawImage(bmp, 0, 0);
  const d = ctx.getImageData(0, 0, bmp.width, bmp.height).data, out = new Float32Array(bmp.width * bmp.height);
  for (let i = 0; i < out.length; i++) out[i] = 0.299 * d[i*4] + 0.587 * d[i*4+1] + 0.114 * d[i*4+2];
  return { data: out, w: bmp.width, h: bmp.height, eightBit: true };
}
export async function loadSet(k) {
  const buf = await (await fetch('../site/workbench/samples/' + k + '.zip')).arrayBuffer();
  const chans = []; let truth = null;
  for (const e of await C.unzip(buf)) {
    const name = e.name.split('/').pop(), ext = name.toLowerCase().split('.').pop();
    if (ext === 'json') { truth = C.normalizeTruth(JSON.parse(new TextDecoder().decode(e.data))); continue; }
    if (/^readme/i.test(name) || ext === 'md' || name.startsWith('.') || !name) continue;
    const r = await readEntry(name, e.data);
    chans.push({ name, role: C.guessRole(name), grid: C.resample(r.data, r.w, r.h), eightBit: !!r.eightBit });
  }
  return { chans, truth };
}
export function phantomSet(seed, v) {
  const r = C.rng(seed * 7 + 1);
  const sh = [(r() - 0.5) * 30, (r() - 0.5) * 30], es = [(r() - 0.5) * 12, (r() - 0.5) * 12];
  const p = C.phantom(seed, { shift: sh, edsShift: es, zLeak: v.zLeak || 0 });
  const g = () => { let u = 0, w = 0; while (!u) u = r(); w = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * w); };
  const ch = p.channels;
  // extra variability: quadrant noise, weaker composition contrast, fewer EDS counts, AFM noise
  const qn = v.qnoise || 0, cc = v.contrast ?? 1;
  for (const q of ['BSD_A','BSD_B','BSD_C','BSD_D']) { const a = ch[q]; for (let i = 0; i < a.length; i++) a[i] = 1 + (a[i] - 1) * cc + qn * g(); }
  if (v.edsScale) { const a = ch.EDS_Cu; for (let i = 0; i < a.length; i++) { const lam = Math.max(0.5, a[i] * v.edsScale); a[i] = lam + Math.sqrt(lam) * g(); } }
  if (v.afmNoise) { const a = ch.AFM_height; for (let i = 0; i < a.length; i++) a[i] += v.afmNoise * g(); }
  const chans = Object.entries(ch).filter(([k]) => !(v.dropQuads && k.startsWith('BSD_'))).map(([k, a]) => ({ name: k, role: C.guessRole(k), grid: a }));
  const px = p.fieldUm / N;
  return { chans, truth: { afmUm: sh.map(x => x * px), edsUm: es.map(x => x * px), fieldUm: p.fieldUm, height: p.truth.height, comp: p.truth.comp } };
}
function separate(q, P) {
  const n = N, [A, B, Cq, D] = q.map(c => c.grid), comp = new Float32Array(n*n), sx = new Float32Array(n*n), sy = new Float32Array(n*n);
  for (let k = 0; k < n*n; k++) { comp[k] = (A[k]+B[k]+Cq[k]+D[k]) / 4; sx[k] = (A[k]-Cq[k]) / ((A[k]+Cq[k]) || 1e-9); sy[k] = (B[k]-D[k]) / ((B[k]+D[k]) || 1e-9); }
  const mx = C.stats(sx).mean, my = C.stats(sy).mean; for (let k = 0; k < n*n; k++) { sx[k] -= mx; sy[k] -= my; }
  const fx = P.slopeBlur ? C.blur(sx, P.slopeBlur) : sx, fy = P.slopeBlur ? C.blur(sy, P.slopeBlur) : sy;
  return { comp, height: C.planeLevel(C.frankotChellappa(fx, fy, n), n) };
}
export function withBsdSum(p, seed) { // no-quadrant sets carry a single BSD image, as the published no_quadrants set does
  const q = phantomSet(seed, {}).chans.filter(c => c.role.startsWith('BSD_')), s = new Float32Array(N * N);
  for (const c of q) for (let i = 0; i < s.length; i++) s[i] += c.grid[i] / 4;
  p.chans.push({ name: 'BSD', role: 'BSD', grid: s }); return p;
}
export function surpriseSet(seed, v) { // conditions outside the tuning range; never used to choose settings
  const p = phantomSet(seed, v), r = C.rng(seed * 13 + 5);
  const g = () => { let u = 0; while (!u) u = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); };
  for (const c of p.chans) {
    if (v.gain && c.role.startsWith('BSD_')) { const k = 1 + (r() - 0.5) * v.gain; for (let i = 0; i < c.grid.length; i++) c.grid[i] *= k; }
    if (v.speckle && c.role === 'SE') for (let i = 0; i < c.grid.length; i++) c.grid[i] *= 1 + v.speckle * g();
    if (v.afmTilt && c.role === 'AFM') for (let i = 0; i < c.grid.length; i++) c.grid[i] += v.afmTilt * ((i % N) - N / 2) / (N / 2) + v.afmTilt * 0.5 * Math.sin(i / N / 20);
    if (v.coarse && c.role === 'EDS') { const f = v.coarse, o = new Float32Array(N * N); for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) o[y*N+x] = c.grid[Math.floor(y/f)*f*N + Math.floor(x/f)*f]; c.grid = o; }
  }
  return v.dropQuads ? withBsdSum(p, seed) : p;
}
export const TUNE_V = [{}, {qnoise:0.02}, {qnoise:0.05, edsScale:0.25}, {contrast:0.4, qnoise:0.02}, {contrast:0.25, qnoise:0.03, edsScale:0.4}, {zLeak:0.15}, {afmNoise:1.5, edsScale:0.15}, {dropQuads:true}, {dropQuads:true, afmNoise:1}, {contrast:0.5, qnoise:0.04, afmNoise:0.8}];
export const SURP_V = [{qnoise:0.08, edsScale:0.1}, {contrast:0.15, qnoise:0.03}, {gain:0.3, qnoise:0.02}, {afmTilt:8, afmNoise:2.5}, {coarse:2, edsScale:0.3}, {zLeak:0.3, qnoise:0.03}, {dropQuads:true, speckle:0.3, afmNoise:2}, {contrast:0.3, qnoise:0.06, edsScale:0.2, afmNoise:1.5}];

export async function groups() {
  const pub = {};
  for (const k of SETS) pub[k] = await loadSet(k);
  pub.brass_512_correlative.chans.push(...(await loadSet('brass_512_correlative_truth')).chans);
  const TUNE = [], SURP = [];
  for (let s = 0; s < 30; s++) { const v = TUNE_V[s % TUNE_V.length]; TUNE.push(v.dropQuads ? withBsdSum(phantomSet(200 + s, v), 200 + s) : phantomSet(200 + s, v)); }
  for (let s = 0; s < 16; s++) SURP.push(surpriseSet(900 + s, SURP_V[s % SURP_V.length]));
  return { pub, TUNE, SURP };
}

// Browser version of the Find It, Measure It analysis core.
// Everything runs locally on Float32Array images of size N x N.
// Simplified from the Python pipeline (src/registration.py, src/bsd_geometry.py,
// src/feature_planner.py); the Python code is the reference.

export const N = 256;

/* ---------- small helpers ---------- */
export function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
function gauss(r) { // Box-Muller
  let u = 0, v = 0;
  while (u === 0) u = r();
  while (v === 0) v = r();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}
export function stats(a) {
  let s = 0, s2 = 0, mn = Infinity, mx = -Infinity, n = 0;
  for (const v of a) { if (!Number.isFinite(v)) continue; s += v; s2 += v * v; n++; if (v < mn) mn = v; if (v > mx) mx = v; }
  const mean = s / n;
  return { mean, std: Math.sqrt(Math.max(0, s2 / n - mean * mean)), min: mn, max: mx };
}
export function pearson(a, b, mask) {
  let n = 0, sa = 0, sb = 0;
  for (let i = 0; i < a.length; i++) if (!mask || mask[i]) { sa += a[i]; sb += b[i]; n++; }
  const ma = sa / n, mb = sb / n;
  let num = 0, da = 0, db = 0;
  for (let i = 0; i < a.length; i++) if (!mask || mask[i]) {
    const x = a[i] - ma, y = b[i] - mb; num += x * y; da += x * x; db += y * y;
  }
  return num / Math.sqrt(da * db || 1);
}
export function normalize(a) {
  const { mean, std } = stats(a);
  const o = new Float32Array(a.length);
  for (let i = 0; i < a.length; i++) o[i] = (a[i] - mean) / (std || 1);
  return o;
}

/* ---------- SEM data bar (info strip) ---------- */
// SEM software (Thermo/FEI, Zeiss, JEOL, Tescan) usually saves the image with a data bar: a strip along the bottom
// (sometimes the top) holding the scale bar, magnification and kV as text on a flat background. Stretched onto the
// grid it would be treated as sample. prepareImage below catches the common case (a bottom bar that starts with
// one exactly constant row); findDataBar also finds bars at the top, bars whose first row is not exactly constant
// (Zeiss) and bars in JPEG files, where compression noise means no row is exactly constant. A bar row has at least
// half its pixels within ±tol of the image range of one value that is at the dark or bright end of the image
// (extreme: the strip background is black or white; text is sparse), or, for a grey strip, at least half its pixels
// within ±greyTol (0.6 % of the range) of any one value: much flatter than any sample row. Counted from the edge,
// allowing up to 2 lines of dense text; kept only if the bar is 2-30 % of the image and the 6 lines next to it have
// under a quarter of their pixels at any of the bar's levels, so a dark pore or a saturated edge of the sample is not
// cut. The same test runs on columns for a bar at the left or right side (section 25). A strip runs from edge to edge,
// so at both ends of its lines (DATABAR.ends of the length) at least DATABAR.endShare of the pixels must be at a bar
// level or an end of the scale; a label box printed in a corner of the image is left to findOverlay (section 30).
export const DATABAR = { flat: 0.5, imgFlat: 0.25, minFrac: 0.02, maxFrac: 0.3, gap: 2, edge: 6, tol: 0.015, extreme: 0.05, grey: true, greyTol: 0.004, sides: true, ends: 0.04, endShare: 0.6 };
export function findDataBar(a, w, h, opts = DATABAR) {
  let lo = Infinity, hi = -Infinity;
  for (let i = 0; i < w * h; i++) { const v = a[i]; if (Number.isFinite(v)) { if (v < lo) lo = v; if (v > hi) hi = v; } }
  const none = { top: 0, bottom: 0, left: 0, right: 0, h, w };
  if (!(hi > lo) || h < 32 || w < 32) return none;
  const binner = tol => { const q = tol * (hi - lo); return { q, nb: Math.ceil((hi - lo) / q) + 2, bin: v => Math.round((v - lo) / q) }; };
  const A = binner(opts.tol), G = binner(opts.greyTol), cntA = new Int32Array(A.nb), cntG = new Int32Array(G.nb);
  // line k from one side: L pixels, the j-th at index at(k, j)
  const near = (at, L, k, B, b) => { let c = 0; for (let j = 0; j < L; j++) { const v = a[at(k, j)]; if (Number.isFinite(v) && Math.abs(B.bin(v) - b) <= 1) c++; } return c / L; };
  const mode = (at, L, k, B, cnt) => { cnt.fill(0); for (let j = 0; j < L; j++) { const v = a[at(k, j)]; if (Number.isFinite(v)) cnt[B.bin(v)]++; }
    let best = 0, b = 0; for (let m = 0; m < B.nb; m++) { const c = (cnt[m - 1] || 0) + cnt[m] + (cnt[m + 1] || 0); if (c > best) { best = c; b = m; } }
    return { share: best / L, b }; };
  const isExtreme = b => b * A.q <= opts.extreme * (hi - lo) || b * A.q >= (1 - opts.extreme) * (hi - lo);
  const side = (at, L, depth) => {
    let k = 0, gap = 0, last = 0; const lev = [];
    while (k < Math.floor(opts.maxFrac * depth) + opts.gap + 1) {
      const md = mode(at, L, k, A, cntA); let ok = null;
      if (md.share >= opts.flat && isExtreme(md.b)) ok = [A, md.b];
      else if (opts.grey) { const mg = mode(at, L, k, G, cntG); if (mg.share >= opts.flat) ok = [G, mg.b]; }
      if (ok) { gap = 0; last = k + 1; lev.push([...ok, k]); } else if (++gap > opts.gap) break;
      k++;
    }
    // grey lines count only at the bar's own background level (at least half of the lines up to its last grey line):
    // a flat sample line next to a black bar is not part of it
    const greys = lev.filter(l => l[0] === G);
    if (greys.length) {
      let gm = 0, gc = 0; for (const [, b] of greys) { const c = greys.filter(l => Math.abs(l[1] - b) <= 1).length; if (c > gc) { gc = c; gm = b; } }
      const lastG = Math.max(...greys.filter(l => Math.abs(l[1] - gm) <= 1).map(l => l[2])), upto = lev.filter(l => l[2] <= lastG).length;
      const kept = lev.filter(l => l[0] === A || (gc >= 0.5 * upto && Math.abs(l[1] - gm) <= 1));
      lev.length = 0; last = 0; let prev = -1;
      for (const l of kept) { if (l[2] - prev - 1 > opts.gap) break; lev.push(l); last = l[2] + 1; prev = l[2]; }
    }
    // candidate ends: on a grey bar the black/white lines after its last grey line may be a frame line (part of the
    // bar) or the image's own flat dark background (the extreme is then the image's darkest level), so the cut steps
    // out from the grey edge one line at a time and the first that passes the edge test is kept
    let ends = [lev];
    if (greys.length && lev.some(l => l[0] === G)) { let i = lev.length; while (i > 0 && lev[i - 1][0] === A) i--;
      ends = []; for (let j = i; j <= lev.length; j++) ends.push(lev.slice(0, j)); }
    for (const e of ends) {
      const end = e.length ? e[e.length - 1][2] + 1 : 0;
      if (end < Math.max(3, opts.minFrac * depth) || end > opts.maxFrac * depth) continue;
      // background, and frame lines at the other extreme (Thermo: black strip, white lines)
      const levels = [...new Map(e.map(([B, b]) => [(B === A ? 'a' : 'g') + b, [B, b]])).values()];
      // a strip runs from edge to edge: at both ends of its lines most pixels are at a bar level or an end of the scale
      // (a label box printed in a corner of the image has sample at one end; section 30)
      if (opts.ends) { const m = Math.max(2, Math.round(opts.ends * L)), barLike = v => Number.isFinite(v) && (isExtreme(A.bin(v)) || levels.some(([B, b]) => Math.abs(B.bin(v) - b) <= 1));
        let okEnds = true; for (const j0 of [0, L - m]) { let c = 0; for (let k = 0; k < end; k++) for (let j = j0; j < j0 + m; j++) if (barLike(a[at(k, j)])) c++; if (c < opts.endShare * end * m) okEnds = false; }
        if (!okEnds) continue; }
      let ok = true; for (let j = 0; j < opts.edge && ok; j++) for (const [B, b] of levels) if (near(at, L, end + j, B, b) >= opts.imgFlat) { ok = false; break; }
      if (ok) return end;
    }
    return 0;
  };
  const bottom = side((k, x) => (h - 1 - k) * w + x, w, h), top = side((k, x) => k * w + x, w, h);
  const right = opts.sides ? side((k, y) => y * w + (w - 1 - k), h, w) : 0, left = opts.sides ? side((k, y) => y * w + k, h, w) : 0;
  return { top, bottom, left, right, h: h - top - bottom, w: w - left - right };
}
// Cut a found bar off: rows at the top/bottom, columns at the left/right.
export function cropBar(a, w, h, bar) {
  const W = w - bar.left - bar.right, H = h - bar.top - bar.bottom, o = new Float32Array(W * H);
  for (let y = 0; y < H; y++) o.set(a.subarray((y + bar.top) * w + bar.left, (y + bar.top) * w + bar.left + W), y * W);
  return o;
}
export function cropRows(a, w, h, top, bottom) {
  return a.slice(top * w, (h - bottom) * w);
}
/* ---------- input clean-up ---------- */
// Run on every loaded image before resampling. (1) Missing pixels (NaN/Inf, e.g. AFM dropouts or
// masked TIFFs) would turn every later sum into NaN: they are filled with the median. (2) SEM
// images usually carry an information bar at the bottom (Thermo/FEI, Zeiss, Tescan), which starts
// with a row of one constant value: the image is cut above it (published sem2surface images:
// 1103 rows, data rows 0-1023).
export function prepareImage(data, w, h, opts = {}) {
  const notes = [];
  let bad = 0; const fin = [];
  for (let i = 0; i < data.length; i += Math.max(1, Math.floor(data.length / 20000))) if (Number.isFinite(data[i])) fin.push(data[i]);
  for (let i = 0; i < data.length; i++) if (!Number.isFinite(data[i])) bad++;
  if (bad) {
    fin.sort((a, b) => a - b); const med = fin.length ? fin[fin.length >> 1] : 0, o = Float32Array.from(data);
    for (let i = 0; i < o.length; i++) if (!Number.isFinite(o[i])) o[i] = med;
    data = o; notes.push(`${bad} missing (NaN) pixel(s) filled with the median`);
  }
  const levels = new Set(); for (let i = 0; i < data.length && levels.size < 64; i += Math.max(1, Math.floor(data.length / 20000))) levels.add(data[i]);
  if (opts.truth !== true && h >= 64 && w >= 64 && levels.size >= 64) { // masks and label maps have constant rows of their own
    for (let y = Math.floor(0.7 * h); y < h - 2; y++) {
      const row = data.subarray(y * w, (y + 1) * w), v0 = row[0];
      let flat = true; for (let x = 1; x < w; x++) if (row[x] !== v0) { flat = false; break; }
      if (!flat) continue;
      { const prev = data.subarray((y - 1) * w, y * w); let pflat = true; for (let x = 1; x < w; x++) if (prev[x] !== prev[0]) { pflat = false; break; } if (pflat) break; } // the bar starts right after real data
      // a constant row inside real data (saturation) is followed by more data like it; a bar is not
      const above = stats(data.subarray((y - 8) * w, y * w)), below = stats(data.subarray((y + 1) * w, h * w));
      if (Math.abs(below.mean - above.mean) > 0.5 * (above.std + 1e-9) || below.std > 1.3 * above.std || below.std < 0.7 * above.std) {
        notes.push(`information bar cut off: rows ${y}–${h - 1} of ${h}`);
        data = data.slice(0, y * w); h = y; break;
      }
    }
  }
  if (opts.overlay && opts.truth !== true) { const ov = findOverlay(data, w, h);
    if (ov.count) { data = inpaint(data, w, h, ov.mask); notes.push(`text / scale bar printed over the image: ${ov.count} pixel(s) (${(100 * ov.count / (w * h)).toFixed(1)} %) filled in from their surroundings`); } }
  const sp = opts.truth === true || opts.despike === false ? { count: 0 } : despike(data, w, h);
  if (sp.count) { data = sp.data; notes.push(`${sp.count} isolated outlier pixel(s) (hot/dead pixels or spikes) replaced by the local median`); }
  return { data, w, h, notes };
}

// Text, a scale bar or a label box printed over the SEM image itself, with no strip (section 30). The software draws
// them in one exact value at an end of the scale (white 255 / 65535 or black 0) with sharp edges. An end of the scale
// is considered only when at least OVERLAY.minExact pixels hold exactly that value (noise spreads sample data), and
// only when that value stands apart from the data: fewer data pixels lie within OVERLAY.jump of the data's 1-99 %
// range of it than OVERLAY.gapRatio times the pixels at it, and than OVERLAY.gapFrac of all data pixels (clipped,
// saturated data runs right up to its clip level: the published Vickers BSD images, clipped stress images).
// Pixels at that value, or within a small tolerance of it (JPEG noise: min(OVERLAY.tol noise sigmas, OVERLAY.tolFrac
// of the 5-95 % range)), are grouped into connected marks; a mark is taken when it is thin like a stroke
// (2 area / edge <= 8 px, more for big images) and most of its edge (OVERLAY.edge) jumps by more than that same
// OVERLAY.jump. A filled box at an end of the scale that holds such marks and fills its bounding rectangle
// (OVERLAY.boxFill) is taken too, unless it spans 90 % of the image (a data strip: cut off by findDataBar). The pixels are then filled in from their surroundings (inpaint). Text drawn in a
// value inside the data range, or over data already at that value, cannot be told from the sample and is left.
export const OVERLAY = { minExact: 20, tol: 4, tolFrac: 0.05, jump: 0.15, gapRatio: 0.2, gapFrac: 0.005, edge: 0.6, thick: 0.004, boxFill: 0.95, minPx: 3, maxFrac: 0.15 };
export function findOverlay(a, w, h, opts = OVERLAY) {
  const n = w * h, mask = new Uint8Array(n), none = { mask, count: 0 };
  const vals = new Set(); for (let i = 0; i < n && vals.size < 20; i += Math.max(1, Math.floor(n / 5000))) vals.add(a[i]);
  if (vals.size < 20) return none;
  let mx = -Infinity, mn = Infinity; for (let i = 0; i < n; i++) { const v = a[i]; if (v > mx) mx = v; if (v < mn) mn = v; }
  let nMx = 0, nMn = 0; for (let i = 0; i < n; i++) { if (a[i] === mx) nMx++; else if (a[i] === mn) nMn++; }
  const useHi = nMx >= opts.minExact, useLo = nMn >= opts.minExact;
  if (!useHi && !useLo) return none;
  const step = Math.max(1, Math.floor(n / 50000)), diffs = [], all = [];
  for (let i = 0; i < n; i += step) { all.push(a[i]); if ((i % w) + 1 < w) diffs.push(Math.abs(a[i + 1] - a[i])); }
  diffs.sort((x, y) => x - y); all.sort((x, y) => x - y);
  const D0 = all[Math.floor(0.95 * (all.length - 1))] - all[Math.floor(0.05 * (all.length - 1))];
  const tol = Math.min(opts.tol * 1.4826 * diffs[diffs.length >> 1] / Math.SQRT2, opts.tolFrac * D0);
  const cand = new Int8Array(n); // +1 at the maximum, -1 at the minimum
  for (let i = 0; i < n; i++) cand[i] = useHi && a[i] >= mx - tol ? 1 : useLo && a[i] <= mn + tol ? -1 : 0;
  const rest = []; for (let i = 0; i < n; i += step) if (!cand[i]) rest.push(a[i]);
  if (rest.length < 100) return none;
  rest.sort((x, y) => x - y);
  const D = rest[Math.floor(0.99 * (rest.length - 1))] - rest[Math.floor(0.01 * (rest.length - 1))], thr = opts.jump * D;
  // the mark value must stand apart from the data: clipped data has many pixels just inside the clip level
  let nearHi = 0, nearLo = 0, cHi = 0, cLo = 0;
  for (let i = 0; i < n; i++) { const c = cand[i]; if (c > 0) cHi++; else if (c < 0) cLo++; else { if (mx - a[i] <= thr) nearHi++; if (a[i] - mn <= thr) nearLo++; } }
  const nRest = n - cHi - cLo, okHi = cHi && nearHi <= Math.min(opts.gapRatio * cHi, opts.gapFrac * nRest), okLo = cLo && nearLo <= Math.min(opts.gapRatio * cLo, opts.gapFrac * nRest);
  if (!okHi || !okLo) for (let i = 0; i < n; i++) if ((cand[i] > 0 && !okHi) || (cand[i] < 0 && !okLo)) cand[i] = 0;
  if (!okHi && !okLo) return none;
  const thick = Math.max(8, opts.thick * Math.max(w, h));
  const lab = new Int32Array(n), comps = [], stack = [];
  for (let i0 = 0; i0 < n; i0++) { if (!cand[i0] || lab[i0]) continue;
    const sg = cand[i0], ext = sg > 0 ? mx : mn, id = comps.length + 1, px = []; let edge = 0, sharp = 0, x0 = w, x1 = 0, y0 = h, y1 = 0;
    lab[i0] = id; stack.push(i0);
    while (stack.length) { const i = stack.pop(), x = i % w, y = (i - x) / w; px.push(i);
      if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y;
      for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) { if (!dx && !dy) continue; const xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
        const j = yy * w + xx;
        if (cand[j] === sg) { if (!lab[j]) { lab[j] = id; stack.push(j); } }
        else if (!dx || !dy) { edge++; if (Math.abs(a[j] - ext) > thr) sharp++; } } }
    comps.push({ id, sg, px, edge, sharp, bb: [x0, x1, y0, y1] }); }
  let count = 0; const take = c => { for (const i of c.px) mask[i] = 1; count += c.px.length; c.taken = true; };
  for (const c of comps) if (c.px.length >= opts.minPx && c.edge && c.sharp >= opts.edge * c.edge && 2 * c.px.length / c.edge <= thick) take(c);
  for (const c of comps) { if (c.taken) continue; const [x0, x1, y0, y1] = c.bb, bw = x1 - x0 + 1, bh = y1 - y0 + 1; if (bw < 8 || bh < 6) continue;
    let fill = 0, marks = 0; for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) { const i = y * w + x; if (lab[i] === c.id) fill++; else if (mask[i]) { fill++; marks++; } }
    if (marks && fill >= opts.boxFill * bw * bh && bw < 0.9 * w && bh < 0.9 * h) take(c); } // a full-width strip is findDataBar's
  if (count > opts.maxFrac * n) return none; // too much: not an overlay
  return { mask, count };
}
// Fill masked pixels from their surroundings: layer by layer from the edge inward (mean of known 8-neighbours),
// then smoothed by Gauss-Seidel sweeps of the 4-neighbour mean (a harmonic fill).
export function inpaint(a, w, h, mask, sweeps = 200) {
  const o = Float32Array.from(a), known = new Uint8Array(w * h); let todo = [];
  for (let i = 0; i < w * h; i++) { if (mask[i]) todo.push(i); else known[i] = 1; }
  const list = todo.slice();
  while (todo.length) { const next = [], done = [];
    for (const i of todo) { const x = i % w, y = (i - x) / w; let s = 0, c = 0;
      for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) { const xx = x + dx, yy = y + dy; if ((dx || dy) && xx >= 0 && yy >= 0 && xx < w && yy < h && known[yy * w + xx]) { s += o[yy * w + xx]; c++; } }
      if (c) { o[i] = s / c; done.push(i); } else next.push(i); }
    if (!done.length) break; for (const i of done) known[i] = 1; todo = next; }
  for (let k = 0; k < sweeps; k++) for (const i of list) { const x = i % w, y = (i - x) / w; let s = 0, c = 0;
    if (x > 0) { s += o[i - 1]; c++; } if (x < w - 1) { s += o[i + 1]; c++; } if (y > 0) { s += o[i - w]; c++; } if (y < h - 1) { s += o[i + w]; c++; }
    o[i] = s / c; }
  return o;
}

// Isolated outliers (hot/dead detector pixels, AFM spikes). A pixel is replaced by the median of
// its 8 neighbours only when it lies outside the whole range of those neighbours by more than
// DESPIKE.k robust noise sigmas AND by DESPIKE.frac of the image's 1-99 % range. A first version
// (8 sigma from the 3 x 3 median) also "fixed" thousands of good pixels on sharp edges and smooth
// height maps; with the neighbour-range rule it leaves clean BSD, EDS and AFM images untouched.
// Images with few grey levels (masks, label maps) are left alone, and callers skip SE images
// (despike: false): SE is speckled by nature (single-pixel highlights on 0.3 % of clean pixels).
export const DESPIKE = { k: 8, frac: 0.1 };
export function despike(a, w = N, h = w, k = DESPIKE.k) {
  const step = Math.max(1, Math.floor(w * h / 50000)), vals = new Set(), sample = [], diffs = [];
  for (let i = 0; i < w * h; i += step) { if (vals.size < 20) vals.add(a[i]); sample.push(a[i]); const x = i % w; if (x + 1 < w) diffs.push(Math.abs(a[i + 1] - a[i])); }
  if (vals.size < 20) return { data: a, count: 0 };
  sample.sort((x, y) => x - y); diffs.sort((x, y) => x - y);
  const range = sample[Math.floor(0.99 * (sample.length - 1))] - sample[Math.floor(0.01 * (sample.length - 1))];
  const sig = Math.max(1.4826 * diffs[diffs.length >> 1] / Math.SQRT2, 1e-12), thr = Math.max(k * sig, DESPIKE.frac * range);
  let count = 0, o = null; const nb = new Float32Array(8);
  for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
    let c = 0, lo = Infinity, hi = -Infinity;
    for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) { if (!dx && !dy) continue; const yy = y + dy, xx = x + dx; if (yy < 0 || yy >= h || xx < 0 || xx >= w) continue; const v = a[yy * w + xx]; nb[c++] = v; if (v < lo) lo = v; if (v > hi) hi = v; }
    const v = a[y * w + x];
    if (v > hi + thr || v < lo - thr) {
      const t = Array.from(nb.subarray(0, c)).sort((p, q) => p - q);
      (o ||= Float32Array.from(a))[y * w + x] = 0.5 * (t[(c - 1) >> 1] + t[c >> 1]); count++;
    }
  }
  return { data: o || a, count };
}
// AFM clean-up before registration: spikes, scan-line offsets and single-line scars, then the plane.
// Line offsets are removed only when the row-to-row jumps are clearly larger than the
// column-to-column ones (LINE_RATIO), and only their fast part, so real slow relief stays.
export const LINE_RATIO = 2, LINE_KEEP = 8, SCAR_RUN = 5;
export function afmClean(a, n = N) {
  const sp = despike(a, n, n);
  let z = planeLevel(sp.data, n);
  const medRows = (img, byRow) => { const m = new Float64Array(n), t = new Float32Array(n);
    for (let j = 0; j < n; j++) { for (let i = 0; i < n; i++) t[i] = byRow ? img[j * n + i] : img[i * n + j]; t.sort(); m[j] = t[n >> 1]; } return m; };
  const hp = m => { const o = new Float64Array(n); for (let j = 0; j < n; j++) { let s = 0, c = 0; for (let k = -3; k <= 3; k++) { const jj = j + k; if (jj >= 0 && jj < n) { s += m[jj]; c++; } } o[j] = m[j] - s / c; } return o; };
  const rms = v => Math.sqrt(v.reduce((s, x) => s + x * x, 0) / v.length);
  const rowHp = hp(medRows(z, true)), colHp = hp(medRows(z, false)), ratio = rms(rowHp) / (rms(colHp) || 1e-12);
  let lines = false, scars = 0;
  if (ratio > LINE_RATIO) {
    // row offsets from the median of row-to-row differences (robust to real relief, which changes
    // sign along a row); only the fast part is removed
    lines = true; const off = new Float64Array(n), t = new Float32Array(n), o = new Float32Array(n * n);
    for (let y = 1; y < n; y++) { for (let x = 0; x < n; x++) t[x] = z[y * n + x] - z[(y - 1) * n + x]; t.sort(); off[y] = off[y - 1] + t[n >> 1]; }
    const lo = new Float64Array(n); for (let y = 0; y < n; y++) { let s = 0, c = 0; for (let k = -LINE_KEEP; k <= LINE_KEEP; k++) { const yy = y + k; if (yy >= 0 && yy < n) { s += off[yy]; c++; } } lo[y] = s / c; }
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[y * n + x] = z[y * n + x] - (off[y] - lo[y]);
    z = o;
  }
  // scars: a pixel that sits far above (or below) both its upper and lower neighbours, in a row
  const d = [];
  for (let y = 1; y < n - 1; y += 2) for (let x = 0; x < n; x += 2) d.push(Math.abs(z[y * n + x] - z[(y - 1) * n + x]));
  d.sort((p, q) => p - q); const sig = 1.4826 * (d[d.length >> 1] || 1e-12), o = Float32Array.from(z);
  // a scar is a run along the row (>= SCAR_RUN px); single pixels are spikes, handled above
  for (let y = 1; y < n - 1; y++) {
    let run = 0;
    for (let x = 0; x <= n; x++) {
      const i = y * n + x, up = x < n ? z[i] - z[i - n] : 0, dn = x < n ? z[i] - z[i + n] : 0;
      if (x < n && Math.sign(up) === Math.sign(dn) && Math.min(Math.abs(up), Math.abs(dn)) > 6 * sig) { run++; continue; }
      if (run >= SCAR_RUN) for (let k = x - run; k < x; k++) { const j = y * n + k; o[j] = 0.5 * (z[j - n] + z[j + n]); scars++; }
      run = 0;
    }
  }
  return { data: planeLevel(o, n), spikes: sp.count, lines, lineRatio: ratio, scars };
}

/* ---------- resampling ---------- */
export function resample(src, w, h, n = N) {
  const o = new Float32Array(n * n);
  for (let y = 0; y < n; y++) {
    const fy = (y + 0.5) * h / n - 0.5, y0 = Math.max(0, Math.min(h - 1, Math.floor(fy))), y1 = Math.min(h - 1, y0 + 1), ty = Math.min(1, Math.max(0, fy - y0));
    for (let x = 0; x < n; x++) {
      const fx = (x + 0.5) * w / n - 0.5, x0 = Math.max(0, Math.min(w - 1, Math.floor(fx))), x1 = Math.min(w - 1, x0 + 1), tx = Math.min(1, Math.max(0, fx - x0));
      const a = src[y0 * w + x0], b = src[y0 * w + x1], c = src[y1 * w + x0], d = src[y1 * w + x1];
      o[y * n + x] = (a * (1 - tx) + b * tx) * (1 - ty) + (c * (1 - tx) + d * tx) * ty;
    }
  }
  return o;
}
export function shiftImage(a, dx, dy, n = N) { // out(x,y) = a(x - dx, y - dy), edge clamp
  const o = new Float32Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const fx = Math.min(n - 1, Math.max(0, x - dx)), fy = Math.min(n - 1, Math.max(0, y - dy));
    const x0 = Math.floor(fx), y0 = Math.floor(fy), x1 = Math.min(n - 1, x0 + 1), y1 = Math.min(n - 1, y0 + 1), tx = fx - x0, ty = fy - y0;
    o[y * n + x] = (a[y0 * n + x0] * (1 - tx) + a[y0 * n + x1] * tx) * (1 - ty) + (a[y1 * n + x0] * (1 - tx) + a[y1 * n + x1] * tx) * ty;
  }
  return o;
}
export function blur(a, r, n = N) {
  if (r <= 0) return a;
  const t = new Float32Array(n * n), o = new Float32Array(n * n);
  if (r >= 3) { // Section 37: running window sums (O(1) per pixel instead of O(r)); same window, same edge handling
    for (let y = 0; y < n; y++) { const b = y * n; let s = 0, c = 0; for (let k = 0; k <= Math.min(r, n - 1); k++) { s += a[b + k]; c++; }
      for (let x = 0; x < n; x++) { t[b + x] = s / c; const xa = x + r + 1, xd = x - r; if (xa < n) { s += a[b + xa]; c++; } if (xd >= 0) { s -= a[b + xd]; c--; } } }
    const s = new Float64Array(n), c = new Int32Array(n);
    for (let k = 0; k <= Math.min(r, n - 1); k++) for (let x = 0; x < n; x++) { s[x] += t[k * n + x]; c[x]++; }
    for (let y = 0; y < n; y++) { for (let x = 0; x < n; x++) o[y * n + x] = s[x] / c[x]; const ya = y + r + 1, yd = y - r;
      if (ya < n) for (let x = 0; x < n; x++) { s[x] += t[ya * n + x]; c[x]++; } if (yd >= 0) for (let x = 0; x < n; x++) { s[x] -= t[yd * n + x]; c[x]--; } }
    return o;
  }
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    let s = 0, c = 0;
    for (let k = -r; k <= r; k++) { const xx = x + k; if (xx >= 0 && xx < n) { s += a[y * n + xx]; c++; } }
    t[y * n + x] = s / c;
  }
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    let s = 0, c = 0;
    for (let k = -r; k <= r; k++) { const yy = y + k; if (yy >= 0 && yy < n) { s += t[yy * n + x]; c++; } }
    o[y * n + x] = s / c;
  }
  return o;
}
export function gradient(a, n = N) {
  const gx = new Float32Array(n * n), gy = new Float32Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const xm = Math.max(0, x - 1), xp = Math.min(n - 1, x + 1), ym = Math.max(0, y - 1), yp = Math.min(n - 1, y + 1);
    gx[y * n + x] = (a[y * n + xp] - a[y * n + xm]) / (xp - xm);
    gy[y * n + x] = (a[yp * n + x] - a[ym * n + x]) / (yp - ym);
  }
  return { gx, gy };
}

/* ---------- FFT ---------- */
// Section 37: bit-reversal and twiddle tables are built once per length (the transform was 70-80 % of the turned
// AFM search); the result is the same transform, with twiddles from a table instead of a running product.
const _fftTab = new Map();
function _fftTables(n) {
  let t = _fftTab.get(n); if (t) return t;
  const rev = new Uint32Array(n); for (let i = 1, j = 0; i < n; i++) { let bit = n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit; rev[i] = j; }
  const cs = new Float64Array(n / 2), sn = new Float64Array(n / 2); for (let k = 0; k < n / 2; k++) { cs[k] = Math.cos(2 * Math.PI * k / n); sn[k] = Math.sin(2 * Math.PI * k / n); }
  t = { rev, cs, sn }; _fftTab.set(n, t); return t;
}
function fft1(re, im, inv) {
  const n = re.length, { rev, cs, sn } = _fftTables(n), sg = inv ? 1 : -1;
  for (let i = 1; i < n; i++) { const j = rev[i]; if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; } }
  for (let len = 2; len <= n; len <<= 1) {
    const half = len >> 1, step = n / len;
    for (let i = 0; i < n; i += len) for (let k = 0; k < half; k++) {
      const wr = cs[k * step], wi = sg * sn[k * step], a = i + k, b = a + half;
      const ar = re[b] * wr - im[b] * wi, ai = re[b] * wi + im[b] * wr;
      re[b] = re[a] - ar; im[b] = im[a] - ai; re[a] += ar; im[a] += ai;
    }
  }
  if (inv) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
}
export function fft2(re, im, inv = false, n = N) {
  const r = new Float64Array(n), i2 = new Float64Array(n);
  for (let y = 0; y < n; y++) {
    for (let x = 0; x < n; x++) { r[x] = re[y * n + x]; i2[x] = im[y * n + x]; }
    fft1(r, i2, inv);
    for (let x = 0; x < n; x++) { re[y * n + x] = r[x]; im[y * n + x] = i2[x]; }
  }
  for (let x = 0; x < n; x++) {
    for (let y = 0; y < n; y++) { r[y] = re[y * n + x]; i2[y] = im[y * n + x]; }
    fft1(r, i2, inv);
    for (let y = 0; y < n; y++) { re[y * n + x] = r[y]; im[y * n + x] = i2[y]; }
  }
}
// 2-D transform of an M x M array whose rows >= `rows` are zero (forward) or whose rows >= `rows` are not needed
// (inverse): those rows are skipped (section 37).
function _fft2Rows(re, im, inv, M, rows) {
  const r = new Float64Array(M), i2 = new Float64Array(M), list = Array.isArray(rows) ? rows : Array.from({ length: rows }, (_, y) => y);
  const doRows = () => { for (const y of list) { const o = y * M; for (let x = 0; x < M; x++) { r[x] = re[o + x]; i2[x] = im[o + x]; } fft1(r, i2, inv); for (let x = 0; x < M; x++) { re[o + x] = r[x]; im[o + x] = i2[x]; } } };
  const doCols = () => { for (let x = 0; x < M; x++) { for (let y = 0; y < M; y++) { r[y] = re[y * M + x]; i2[y] = im[y * M + x]; } fft1(r, i2, inv); for (let y = 0; y < M; y++) { re[y * M + x] = r[y]; im[y * M + x] = i2[y]; } } };
  if (inv) { doCols(); doRows(); } else { doRows(); doCols(); }
}

/* ---------- registration: windowed phase correlation ---------- */
// Returns the shift (dx, dy) in pixels such that shiftImage(moving, dx, dy) lines up with ref.
// Sign-blind: anti-correlated channels (e.g. Cu counts vs BSD brightness) register too.
export function phaseCorrelate(ref, mov, n = N, opts = {}) {
  // Defaults tuned on the phantom over seeds (EDS 0.54 -> 0.14 px, AFM 0.10 -> 0.03 px mean error):
  // a 1 px pre-blur suppresses shot noise (EDS counts) and |R|^0.5 whitening sits between
  // plain cross-correlation (blunt peak) and phase correlation (noise-dominated at high f).
  const whiten = opts.whiten ?? 0.5, ups = opts.upsample ?? 4, pre = opts.blur ?? 1;
  const a = normalize(pre ? blur(ref, pre, n) : ref), b = normalize(pre ? blur(mov, pre, n) : mov);
  const win = new Float64Array(n);
  for (let i = 0; i < n; i++) win[i] = 0.5 - 0.5 * Math.cos(2 * Math.PI * i / (n - 1));
  const ar = new Float64Array(n * n), ai = new Float64Array(n * n), br = new Float64Array(n * n), bi = new Float64Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) { const w = win[x] * win[y]; ar[y * n + x] = a[y * n + x] * w; br[y * n + x] = b[y * n + x] * w; }
  { // section 38: both real images in one transform (a + i b), split by symmetry
    const zr = Float64Array.from(ar), zi = Float64Array.from(br); fft2(zr, zi, false, n);
    for (let ky = 0; ky < n; ky++) { const my = ((n - ky) % n) * n; for (let kx = 0; kx < n; kx++) { const k = ky * n + kx, m = my + (n - kx) % n, a1 = zr[k], b1 = zi[k], c1 = zr[m], d1 = zi[m];
      ar[k] = (a1 + c1) / 2; ai[k] = (b1 - d1) / 2; br[k] = (b1 + d1) / 2; bi[k] = (c1 - a1) / 2; } } }
  const cr = new Float64Array(n * n), ci = new Float64Array(n * n);
  for (let k = 0; k < n * n; k++) {
    const re = ar[k] * br[k] + ai[k] * bi[k], im = ai[k] * br[k] - ar[k] * bi[k];
    const m = Math.pow(Math.hypot(re, im) + 1e-12, whiten);
    cr[k] = re / m; ci[k] = im / m;
  }
  const Rr = Float64Array.from(cr), Ri = Float64Array.from(ci); // keep the spectrum for refinement
  fft2(cr, ci, true, n);
  let best = -1, bk = 0, sign = 1;
  for (let k = 0; k < n * n; k++) { const v = Math.abs(cr[k]); if (v > best) { best = v; bk = k; sign = Math.sign(cr[k]) || 1; } }
  const py = Math.floor(bk / n), px = bk % n;
  // sub-pixel: matrix-multiply DFT upsampling around the integer peak
  // (Guizar-Sicairos, Thurman & Fienup 2008); no pull towards whole pixels
  let [dx, dy] = opts.coarse ? [px > n / 2 ? px - n : px, py > n / 2 ? py - n : py] : upsampledPeak(Rr, Ri, px > n / 2 ? px - n : px, py > n / 2 ? py - n : py, sign, ups, n);
  // second peak and side-lobe statistics outside a 5 px neighbourhood
  let second = 0, s1 = 0, s2 = 0, ns = 0;
  for (let k = 0; k < n * n; k++) {
    const y = Math.floor(k / n), x = k % n;
    const ddx = Math.min(Math.abs(x - px), n - Math.abs(x - px)), ddy = Math.min(Math.abs(y - py), n - Math.abs(y - py));
    if (ddx <= 5 && ddy <= 5) continue;
    const v = sign * cr[k]; s1 += v; s2 += v * v; ns++;
    if (Math.abs(cr[k]) > second) second = Math.abs(cr[k]);
  }
  const ratio = best / (second || 1e-9);
  const mu = s1 / ns, sd = Math.sqrt(Math.max(1e-30, s2 / ns - mu * mu));
  const psr = (best - mu) / sd; // peak-to-sidelobe ratio
  // PSR separates true pairs (EDS, AFM: 19-55 on the phantom) from unrelated images (4-10)
  // far better than the peak ratio; 8 -> 0, 20 -> 1
  const confidence = Math.max(0, Math.min(1, (psr - 8) / 12));
  // The PSR scale above was calibrated with the default blur / whitening. Callers that use other
  // settings for the offset take the confidence from a default-settings run (registrationConfidence).
  if (opts.coarse) return { dx, dy, peak: best, ratio, psr, confidence, inverted: sign < 0 };
  let r = Math.abs(pearson(ref, shiftImage(mov, dx, dy, n), interiorMask(dx, dy, n))), refined = false;
  // Gauss-Newton refinement on the pixels (benchmark over 20 phantoms: AFM 0.027 -> 0.010 px,
  // EDS 0.135 -> 0.058 px mean error). Only for pairs that measure the same quantity (aligned
  // |r| >= 0.5): with a cross-modality pair (e.g. AFM vs SE) a pixel-difference fit is not valid.
  if (opts.refine !== false && r >= 0.5) {
    const hp = opts.refineHighpass ?? 6; // remove slow structure (integration drift) before the pixel fit
    const band = x => { if (!hp) return x; const lo = blur(x, hp, n), o = new Float32Array(n * n); for (let i = 0; i < n * n; i++) o[i] = x[i] - lo[i]; return o; };
    const [rx, ry] = refineShift(band(a), band(b), dx, dy, n);
    refined = rx !== dx || ry !== dy;
    if (refined) { dx = rx; dy = ry; r = Math.abs(pearson(ref, shiftImage(mov, dx, dy, n), interiorMask(dx, dy, n))); }
  }
  return { dx, dy, peak: best, ratio, psr, confidence, inverted: sign < 0, r, refined };
}
// Minimise Σ (a·S + b + c·x + d·y − R)² over the shift, S = mov shifted by (dx, dy). The gain a
// absorbs contrast and its sign, the plane absorbs AFM tilt and integration drift. A step that
// moves more than `guard` px from the starting shift is rejected (the start was already sub-pixel).
function refineShift(R, M, dx, dy, n, iters = 8, guard = 0.5) {
  const x0 = dx, y0 = dy;
  for (let it = 0; it < iters; it++) {
    const S = shiftImage(M, dx, dy, n), { gx, gy } = gradient(S, n), mask = interiorMask(dx, dy, n);
    const A = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]], v = [0, 0, 0, 0], row = [0, 1, 0, 0];
    for (let i = 0; i < n * n; i++) {
      if (!mask[i]) continue;
      row[0] = S[i]; row[2] = (i % n) / n - 0.5; row[3] = Math.floor(i / n) / n - 0.5;
      for (let p = 0; p < 4; p++) { v[p] += row[p] * R[i]; for (let q = 0; q < 4; q++) A[p][q] += row[p] * row[q]; }
    }
    const c = solveN(A, v);
    let h11 = 0, h12 = 0, h22 = 0, g1 = 0, g2 = 0;
    for (let i = 0; i < n * n; i++) {
      if (!mask[i]) continue;
      const e = c[0] * S[i] + c[1] + c[2] * ((i % n) / n - 0.5) + c[3] * (Math.floor(i / n) / n - 0.5) - R[i];
      const jx = -c[0] * gx[i], jy = -c[0] * gy[i];
      h11 += jx * jx; h12 += jx * jy; h22 += jy * jy; g1 += jx * e; g2 += jy * e;
    }
    const det = h11 * h22 - h12 * h12;
    if (!(Math.abs(det) > 1e-12)) break;
    const ux = -(h22 * g1 - h12 * g2) / det, uy = -(h11 * g2 - h12 * g1) / det;
    dx += ux; dy += uy;
    if (Math.hypot(ux, uy) < 1e-3) break;
  }
  return Math.hypot(dx - x0, dy - y0) > guard || !Number.isFinite(dx + dy) ? [x0, y0] : [dx, dy];
}
// Evaluate real(sign * IDFT(R)) on a fine lattice around (cx, cy); two passes (1/8 px, then 1/(8·ups) px).
function upsampledPeak(Rr, Ri, cx, cy, sign, ups, n) {
  const f = new Float64Array(n);
  for (let k = 0; k < n; k++) f[k] = (k < n / 2 ? k : k - n) / n;
  for (const [step, half] of [[1 / 8, 1.5], [1 / (8 * ups), 1.5 / 8]]) {
    const K = Math.round(half / step), L = 2 * K + 1;
    // T[v][j] = sum_u R[v][u] exp(2πi f_u x_j)
    const Tr = new Float64Array(n * L), Ti = new Float64Array(n * L);
    const cxr = new Float64Array(n * L), cxi = new Float64Array(n * L);
    for (let u = 0; u < n; u++) for (let j = 0; j < L; j++) { const t = 2 * Math.PI * f[u] * (cx + (j - K) * step); cxr[u * L + j] = Math.cos(t); cxi[u * L + j] = Math.sin(t); }
    for (let v = 0; v < n; v++) for (let u = 0; u < n; u++) {
      const rr = Rr[v * n + u], ri = Ri[v * n + u];
      for (let j = 0; j < L; j++) { const er = cxr[u * L + j], ei = cxi[u * L + j]; Tr[v * L + j] += rr * er - ri * ei; Ti[v * L + j] += rr * ei + ri * er; }
    }
    const cyr = new Float64Array(L * n), cyi = new Float64Array(L * n);
    for (let i = 0; i < L; i++) for (let v = 0; v < n; v++) { const t = 2 * Math.PI * f[v] * (cy + (i - K) * step); cyr[i * n + v] = Math.cos(t); cyi[i * n + v] = Math.sin(t); }
    let bv = -Infinity, bi = 0, bj = 0;
    for (let i = 0; i < L; i++) {
      for (let j = 0; j < L; j++) {
        let acc = 0;
        for (let v = 0; v < n; v++) acc += Tr[v * L + j] * cyr[i * n + v] - Ti[v * L + j] * cyi[i * n + v];
        acc *= sign;
        if (acc > bv) { bv = acc; bi = i; bj = j; }
      }
    }
    cx += (bj - K) * step; cy += (bi - K) * step;
  }
  return [cx, cy];
}
// Offset with the channel's tuned settings, confidence on the calibrated default-settings scale.
export function registerChannel(ref, mov, opts = {}, n = N) {
  const pc = phaseCorrelate(ref, mov, n, opts);
  if (!opts || !Object.keys(opts).length) return pc;
  const p0 = phaseCorrelate(ref, mov, n, { refine: false });
  return { ...pc, psrTuned: pc.psr, psr: p0.psr, confidence: p0.confidence };
}
// Rotate by `deg` and scale by `scale` about the image centre (bilinear, edge clamp).
export function warpRS(a, deg, scale, n = N) {
  const t = deg * Math.PI / 180, c = (n - 1) / 2, ct = Math.cos(t), st = Math.sin(t), o = new Float32Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const X = (x - c) / scale, Y = (y - c) / scale;
    let fx = c + ct * X + st * Y, fy = c - st * X + ct * Y;
    fx = Math.min(n - 1, Math.max(0, fx)); fy = Math.min(n - 1, Math.max(0, fy));
    const x0 = Math.floor(fx), y0 = Math.floor(fy), x1 = Math.min(n - 1, x0 + 1), y1 = Math.min(n - 1, y0 + 1), tx = fx - x0, ty = fy - y0;
    o[y * n + x] = (a[y0 * n + x0] * (1 - tx) + a[y0 * n + x1] * tx) * (1 - ty) + (a[y1 * n + x0] * (1 - tx) + a[y1 * n + x1] * tx) * ty;
  }
  return o;
}
// A second instrument's scan (AFM) is often a little rotated or scaled against the SEM. Search
// rotation (±ROT_RANGE°) and scale (±SCALE_RANGE) for the best pixel match (|r| after the
// whole-pixel shift, both images blurred 1 px so half-pixel offsets do not matter). Keep the warp
// only when it removes more than RS_GAIN of the misfit (1 - r); only for pairs that measure the
// same thing (AFM vs BSD height, r >= 0.5), since r means little across modalities.
export const ROT_RANGE = 3, SCALE_RANGE = 0.04, RS_GAIN = 0.2;
export function registerRotScale(ref, mov, opts = {}, n = N) {
  const o = { ...opts, coarse: true }, rb = blur(ref, 1, n);
  const fitAt = (d, s) => { const w = d || s !== 1 ? warpRS(mov, d, s, n) : mov, pc = phaseCorrelate(ref, w, n, o);
    return Math.abs(pearson(rb, blur(shiftImage(w, pc.dx, pc.dy, n), 1, n), interiorMask(pc.dx, pc.dy, n))); };
  const r0 = fitAt(0, 1);
  const none = { angle: 0, scale: 1, warped: mov, r0, r: r0, used: false };
  if (r0 < 0.5) return none;
  let bestD = 0, bestS = 1, bestR = r0;
  const tryAt = (d, s) => { const r = fitAt(d, s); if (r > bestR) { bestR = r; bestD = d; bestS = s; } };
  for (let d = -ROT_RANGE; d <= ROT_RANGE + 1e-9; d += 0.75) if (d) tryAt(d, 1);
  for (const f of [-1, -0.5, 0.5, 1]) tryAt(bestD, 1 + f * SCALE_RANGE);
  const d0 = bestD; for (const dd of [-0.375, 0.375]) tryAt(d0 + dd, bestS);
  const s0 = bestS; for (const ds of [-0.01, 0.01]) tryAt(bestD, s0 + ds);
  const use = (bestD || bestS !== 1) && (1 - bestR) < (1 - RS_GAIN) * (1 - r0);
  return use ? { angle: bestD, scale: bestS, warped: warpRS(mov, bestD, bestS, n), r0, r: bestR, used: true } : { ...none, r: bestR };
}
/* ---------- EDS map drifted during a long acquisition ---------- */
// An EDS map takes minutes, so the stage or beam drifts while it is taken: the map comes out a little turned,
// stretched along one axis or sheared against the SEM, and one shift no longer fits the whole field.
// warpAffine maps output (x, y) to the source point (about the centre): stretch x by 1/sx, y by 1/sy, shear
// rows sideways by sh, then turn by deg. registerAffine searches these by coordinate descent for the best
// pixel match (|r| after the whole-pixel shift, both blurred `fitBlur` px) and keeps the warp only when it
// removes more than `gain` of the misfit (1 - r), and only for pairs that already match (r0 >= minR).
export const EDS_AFFINE = { rot: 3, rotStep: 0.75, scale: 0.06, shear: 0.04, rounds: 2, fitBlur: 2, minR: 0.5, gain: 0.2, noisyR: 0.99, noisyBlur: 4, noisyGain: 0.12 };
export function warpAffine(a, p, n = N) {
  const { deg = 0, sx = 1, sy = 1, sh = 0 } = p, t = deg * Math.PI / 180, c = (n - 1) / 2, ct = Math.cos(t), st = Math.sin(t), o = new Float32Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const Y = (y - c) / sy, X = (x - c) / sx + sh * Y;
    let fx = c + ct * X + st * Y, fy = c - st * X + ct * Y;
    fx = Math.min(n - 1, Math.max(0, fx)); fy = Math.min(n - 1, Math.max(0, fy));
    const x0 = Math.floor(fx), y0 = Math.floor(fy), x1 = Math.min(n - 1, x0 + 1), y1 = Math.min(n - 1, y0 + 1), tx = fx - x0, ty = fy - y0;
    o[y * n + x] = (a[y0 * n + x0] * (1 - tx) + a[y0 * n + x1] * tx) * (1 - ty) + (a[y1 * n + x0] * (1 - tx) + a[y1 * n + x1] * tx) * ty;
  }
  return o;
}
export function registerAffine(ref, mov, regOpts = REG_OPTS.EDS, cfg = EDS_AFFINE, n = N, verify = null) {
  // Low-count maps: counting noise sets a ceiling on the match (the blurred map's variance against the Immerkaer noise
  // left after the fitBlur box). Below noisyR the fit compares maps blurred by noisyBlur instead, so that noise does
  // not hide the gain of a real warp (section 24).
  const bm0 = blur(mov, cfg.fitBlur, n), vb = stats(bm0).std ** 2, nb = noiseSigma(mov, n) ** 2 / (2 * cfg.fitBlur + 1) ** 2;
  const rMax = vb > 0 ? Math.sqrt(Math.max(0, 1 - nb / vb)) : 1, noisy = rMax < cfg.noisyR;
  if (noisy) cfg = { ...cfg, fitBlur: cfg.noisyBlur, gain: cfg.noisyGain };
  const o = { ...regOpts, coarse: true }, rb = blur(ref, cfg.fitBlur, n), id = { deg: 0, sx: 1, sy: 1, sh: 0 };
  const isId = p => !p.deg && p.sx === 1 && p.sy === 1 && !p.sh;
  const fitAt = p => { const w = isId(p) ? mov : warpAffine(mov, p, n), pc = phaseCorrelate(ref, w, n, o);
    return Math.abs(pearson(rb, blur(shiftImage(w, pc.dx, pc.dy, n), cfg.fitBlur, n), interiorMask(pc.dx, pc.dy, n))); };
  const r0 = fitAt(id), none = { params: id, warped: mov, r0, r: r0, rMax, noisy, used: false };
  if (!(r0 >= cfg.minR)) return none;
  let best = { ...id }, bestR = r0;
  const tryAt = p => { const r = fitAt(p); if (r > bestR) { bestR = r; best = p; } };
  for (let d = -cfg.rot; d <= cfg.rot + 1e-9; d += cfg.rotStep) if (d) tryAt({ ...best, deg: d });
  let steps = { deg: cfg.rotStep / 2, sx: cfg.scale / 2, sy: cfg.scale / 2, sh: cfg.shear / 2 };
  for (const f of [-1, -0.5, 0.5, 1]) tryAt({ ...best, sx: 1 + f * cfg.scale });
  for (const f of [-1, -0.5, 0.5, 1]) tryAt({ ...best, sy: 1 + f * cfg.scale });
  for (const f of [-1, -0.5, 0.5, 1]) tryAt({ ...best, sh: f * cfg.shear });
  for (let k = 0; k < cfg.rounds; k++) {
    for (const key of ['deg', 'sx', 'sy', 'sh']) { const b = best[key]; for (const sgn of [-1, 1]) tryAt({ ...best, [key]: b + sgn * steps[key] }); }
    steps = Object.fromEntries(Object.entries(steps).map(([k2, v]) => [k2, v / 2]));
  }
  const better = (a, b) => (1 - b) < (1 - cfg.gain) * (1 - a);
  let use = !isId(best) && better(r0, bestR), v = null;
  if (use && verify) { // re-score both with the registration the channel really gets: a warp that only wins under a wrong shift is dropped
    const fitV = w => { const pc = verify(ref, w); return Math.abs(pearson(rb, blur(shiftImage(w, pc.dx, pc.dy, n), cfg.fitBlur, n), interiorMask(pc.dx, pc.dy, n))); };
    const w = warpAffine(mov, best, n); v = [fitV(mov), fitV(w)]; use = better(v[0], v[1]);
    if (use) return { params: best, warped: w, r0, r: bestR, rMax, noisy, verified: v, used: true };
  }
  return use ? { params: best, warped: warpAffine(mov, best, n), r0, r: bestR, rMax, noisy, used: true } : { ...none, r: bestR, verified: v };
}
// EDS drift that bends the map (section 31). Drift changes over the minutes a map takes, and a map is scanned row
// by row, so the misplacement is a smooth function of the row (time): b(y) = (bx(y), by(y)), not one turn, stretch
// or shear for the whole map. registerBend measures the shift of 15 overlapping row bands against the composition
// by correlation (both smoothed, smooth shading taken out; search +-6 px around the whole-map shift, sub-pixel by a
// parabola). Bands that a cubic through all the other bands does not predict within maxResid px are dropped (leave
// one out), then polynomials of degree 3 and 5 in the row are fitted (weighted, outliers dropped again) and the one
// with the larger F (bend against one shift for the whole map, per extra parameter) is kept. The bend is used only
// on maps with enough counts (not noisy), when F >= minF, it moves rows by minAmp..maxAmp px, and the map then matches
// at least as well under the page's own EDS registration. The fit is held flat past the outer bands, its value at
// the centre row is taken away (the map's offset stays for the registration, as with registerAffine), and the map is
// unbent row by row.
export const EDS_BEND = { bands: 15, search: 6, blur: 2, noisyBlur: 4, degs: [3, 5], minBands: 12, minPeak: 0.2, maxResid: 1.5, minR: 0.5, noisyR: 0.99, minF: 15, minAmp: 1.6, maxAmp: 8, rDrop: 0.002, looDeg: 3, hp: 20 };
export function unbend(a, bx, by, n = N) { // out(X, Y) = a(X - bx(y), y) with y + by(y) = Y
  const o = new Float32Array(n * n), at = (f, y) => { const y0 = Math.min(n - 1, Math.max(0, Math.floor(y))), y1 = Math.min(n - 1, y0 + 1), t = Math.min(1, Math.max(0, y - y0)); return f[y0] * (1 - t) + f[y1] * t; };
  for (let Y = 0; Y < n; Y++) { let y = Y; for (let k = 0; k < 3; k++) y = Y - at(by, y); const sx = at(bx, y);
    for (let X = 0; X < n; X++) o[Y * n + X] = sampleBilinear(a, Math.min(n - 1, Math.max(0, X - sx)), Math.min(n - 1, Math.max(0, y)), n); }
  return o;
}
export function registerBend(ref, mov, cfg = EDS_BEND, n = N, verify = (a, b) => registerEDS(a, b)) {
  const bm0 = blur(mov, 2, n), vb = stats(bm0).std ** 2, nb = noiseSigma(mov, n) ** 2 / 25;
  const rMax = vb > 0 ? Math.sqrt(Math.max(0, 1 - nb / vb)) : 1, noisy = rMax < cfg.noisyR, fb = noisy ? cfg.noisyBlur : cfg.blur;
  const g = verify(ref, mov), R = blur(ref, fb, n), M = blur(mov, fb, n);
  const fitV = (w, pc = verify(ref, w)) => Math.abs(pearson(R, blur(shiftImage(w, pc.dx, pc.dy, n), fb, n), interiorMask(pc.dx, pc.dy, n)));
  const r0 = fitV(mov, g), none = { used: false, r0, r: r0, noisy, warped: mov, pc: g }; // pc = registerEDS(ref, warped map): reused by the caller, it is the slow step
  if (!(r0 >= cfg.minR) || noisy) return none; // few counts: noise, or a stretch registerAffine missed, fits as a bend as well as a real one does (section 31), so such maps are left alone
  const sgn = pearson(R, shiftImage(M, g.dx, g.dy, n), interiorMask(g.dx, g.dy, n)) < 0 ? -1 : 1;
  const hpf = a => { const lo = blur(a, cfg.hp, n), o = new Float32Array(n * n); for (let i = 0; i < n * n; i++) o[i] = a[i] - lo[i];
    for (let y = 0; y < n; y++) { let s = 0; for (let x = 0; x < n; x++) s += o[y * n + x]; s /= n; for (let x = 0; x < n; x++) o[y * n + x] -= s; } return o; } // each row's mean too: scan-line streaks in the BSD reference are row-constant, carry no position, and pulled bands to false bends (section 32)
   , Rh = hpf(R), Mh = hpf(M); // smooth shading taken out: it would pull the band shifts
  const hh = Math.floor(n / (cfg.bands + 1)), S = cfg.search, gx = Math.round(g.dx), gy = Math.round(g.dy), pts = [], W2 = 2 * S + 1;
  for (let k = 1; k <= cfg.bands; k++) { const yc = Math.round(k * n / (cfg.bands + 1)), y0 = Math.max(0, yc - hh), y1 = Math.min(n, yc + hh);
    const sc = new Float64Array(W2 * W2).fill(NaN); let best = -Infinity, bu = 0, bv = 0;
    const at = (u, v) => { const o = (v + S) * W2 + u + S; if (!Number.isNaN(sc[o])) return; const U = gx + u, V = gy + v; let sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0, c = 0;
      for (let y = y0; y < y1; y++) { const yy = y + V; if (yy < 2 || yy >= n - 2) continue;
        for (let x = 8; x < n - 8; x++) { const xx = x + U; if (xx < 2 || xx >= n - 2) continue; const p = Mh[y * n + x], q = Rh[yy * n + xx]; sa += p; sb += q; saa += p * p; sbb += q * q; sab += p * q; c++; } }
      if (c < 200) { sc[o] = -Infinity; return; } const cov = sab - sa * sb / c, va = saa - sa * sa / c, vb2 = sbb - sb * sb / c, r = va > 0 && vb2 > 0 ? sgn * cov / Math.sqrt(va * vb2) : -Infinity;
      sc[o] = r; if (r > best) { best = r; bu = u; bv = v; } };
    for (let v = -S; v <= S; v += 2) for (let u = -S; u <= S; u += 2) at(u, v); // coarse 2 px grid (the smoothed peak is wider), then the neighbours of the best
    for (let it = 0; it < 3; it++) { const u0 = bu, v0 = bv; for (let v = Math.max(-S, v0 - 1); v <= Math.min(S, v0 + 1); v++) for (let u = Math.max(-S, u0 - 1); u <= Math.min(S, u0 + 1); u++) at(u, v); if (bu === u0 && bv === v0) break; }
    if (!(best >= cfg.minPeak) || Math.abs(bu) === S || Math.abs(bv) === S) continue;
    const q = (u, v) => sc[(v + S) * W2 + u + S], par = (a, b, c) => { const d = a - 2 * b + c; return Number.isFinite(d) && d < 0 ? 0.5 * (a - c) / d : 0; };
    pts.push({ y: (y0 + y1 - 1) / 2, tx: gx + bu + par(q(bu - 1, bv), best, q(bu + 1, bv)), ty: gy + bv + par(q(bu, bv - 1), best, q(bu, bv + 1)), w: best * best }); }
  if (pts.length < cfg.minBands) return { ...none, bands: pts.length };
  const c = (n - 1) / 2;
  const fit = (ps, key, D) => { // weighted least squares in t = (y - c) / c
    const m = D + 1, A = Array.from({ length: m }, () => new Float64Array(m + 1));
    for (const p of ps) { const t = (p.y - c) / c, b = Array.from({ length: m }, (_, i) => t ** i); for (let i = 0; i < m; i++) { for (let j = 0; j < m; j++) A[i][j] += p.w * b[i] * b[j]; A[i][m] += p.w * b[i] * p[key]; } }
    for (let i = 0; i < m; i++) { let piv = i; for (let r = i + 1; r < m; r++) if (Math.abs(A[r][i]) > Math.abs(A[piv][i])) piv = r; [A[i], A[piv]] = [A[piv], A[i]];
      if (Math.abs(A[i][i]) < 1e-12) return null; for (let r = 0; r < m; r++) if (r !== i) { const f = A[r][i] / A[i][i]; for (let j = i; j <= m; j++) A[r][j] -= f * A[i][j]; } }
    const co = A.map((row, i) => row[m] / row[i]); return y => { const t = (y - c) / c; let s2 = 0; for (let i = 0; i < m; i++) s2 += co[i] * t ** i; return s2; }; };
  let pk = pts.slice(); // bands that disagree with a cubic through all the others (leave one out) are dropped first: a high-degree fit would bend to take them in
  for (let it = 0; it < 3 && pk.length > cfg.minBands; it++) { let worst = -1, wd = cfg.maxResid;
    for (let i = 0; i < pk.length; i++) { const o = pk.filter((_, j) => j !== i), gx = fit(o, 'tx', cfg.looDeg), gy = fit(o, 'ty', cfg.looDeg); if (!gx || !gy) continue;
      const d = Math.hypot(pk[i].tx - gx(pk[i].y), pk[i].ty - gy(pk[i].y)); if (d > wd) { wd = d; worst = i; } }
    if (worst < 0) break; pk.splice(worst, 1); }
  let best = null;
  for (const D of cfg.degs) { if (pk.length < D + 4) continue; let ps = pk, fx = null, fy = null;
    for (let it = 0; it < 3; it++) { fx = fit(ps, 'tx', D); fy = fit(ps, 'ty', D); if (!fx || !fy) break;
      const keep = ps.filter(p => Math.hypot(p.tx - fx(p.y), p.ty - fy(p.y)) <= cfg.maxResid); if (keep.length === ps.length || keep.length < cfg.minBands) break; ps = keep; }
    if (!fx || !fy || ps.length < cfg.minBands) continue;
    const W = ps.reduce((s2, p) => s2 + p.w, 0), k = ps.length, mx = ps.reduce((s2, p) => s2 + p.w * p.tx, 0) / W, my = ps.reduce((s2, p) => s2 + p.w * p.ty, 0) / W;
    const s0 = ps.reduce((s2, p) => s2 + p.w * ((p.tx - mx) ** 2 + (p.ty - my) ** 2), 0) / W * k, s1 = ps.reduce((s2, p) => s2 + p.w * ((p.tx - fx(p.y)) ** 2 + (p.ty - fy(p.y)) ** 2), 0) / W * k;
    const F = ((s0 - s1) / (2 * D)) / (Math.max(s1, 1e-9) / (2 * (k - D - 1))); // the bend against one shift for the whole map, per extra parameter
    if (!best || F > best.F) best = { D, F, fx, fy, bands: k, rp: Math.sqrt(s1 / k), lo: Math.min(...ps.map(p => p.y)), hi: Math.max(...ps.map(p => p.y)) }; }
  if (!best) return none;
  const bx = new Float32Array(n), by = new Float32Array(n), x0 = best.fx(c), y0c = best.fy(c); let amp = 0;
  for (let y = 0; y < n; y++) { const yy = Math.min(best.hi, Math.max(best.lo, y)); bx[y] = best.fx(yy) - x0; by[y] = best.fy(yy) - y0c; // held flat past the outer bands: no polynomial swing at the map edges
    amp = Math.max(amp, Math.hypot(bx[y], by[y])); }
  const info = { amp, F: best.F, deg: best.D, bands: best.bands, rp: best.rp, pts };
  if (!(amp >= cfg.minAmp && amp <= cfg.maxAmp && best.F >= cfg.minF)) return { ...none, ...info };
  const w = unbend(mov, bx, by, n), pw = verify(ref, w), r1 = fitV(w, pw), use = r1 >= r0 - cfg.rDrop;
  return { used: use, r0, r: r1, noisy, ...info, bx, by, warped: use ? w : mov, pc: use ? pw : g };
}
export function interiorMask(dx, dy, n = N) {
  const m = new Uint8Array(n * n), pad = 8;
  const x0 = Math.max(pad, Math.ceil(dx) + pad), x1 = Math.min(n - pad, n + Math.floor(dx) - pad);
  const y0 = Math.max(pad, Math.ceil(dy) + pad), y1 = Math.min(n - pad, n + Math.floor(dy) - pad);
  for (let y = y0; y < y1; y++) for (let x = x0; x < x1; x++) m[y * n + x] = 1;
  return m;
}

/* ---------- AFM image flipped or turned by quarter turns ---------- */
// AFM software often stores the first row at the bottom (Nanoscope, Gwyddion export), and the AFM stage can be
// turned 90° or 180° against the SEM. orientGrid applies one of the 8 square symmetries: k & 3 quarter turns
// (counter-clockwise on screen) after a left-right mirror when k >= 4. Quarter turns swap the image sides, so on a
// non-square AFM image only k = 0, 2, 4, 6 (mirrors and the half turn) are tried.
export const ORIENT_NAMES = ['as loaded', 'turned 90°', 'turned 180°', 'turned 270°', 'mirrored left-right', 'mirrored, turned 90°', 'flipped top-bottom', 'mirrored, turned 270°'];
export function orientGrid(a, k, n = N) {
  if (!k) return a;
  const o = new Float32Array(n * n), r = k & 3, m = k >= 4, L = n - 1;
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    let u = x, v = y; // output (x, y) reads source (u, v): undo the turn, then the mirror
    if (r === 1) { u = L - y; v = x; } else if (r === 2) { u = L - x; v = L - y; } else if (r === 3) { u = y; v = L - x; }
    if (m) u = L - u;
    o[y * n + x] = a[v * n + u];
  }
  return o;
}
export const ORIENT = { accept: 0.25, gain: 0.15 };
// score(grid) -> confidence of the match of that AFM grid. Tries the other orientations only when the image as
// loaded matches poorly (confidence < accept), and switches only to a clearly better one.
export function findOrientation(score, afm, n = N, square = true, opts = ORIENT) {
  const c0 = score(afm), tried = [[0, c0]];
  if (c0 >= opts.accept) return { k: 0, data: afm, conf0: c0, conf: c0, tried };
  let best = 0, bc = c0, bd = afm;
  for (let k = 1; k < 8; k++) { if (!square && (k & 1)) continue;
    const g = orientGrid(afm, k, n), c = score(g); tried.push([k, c]);
    if (c > bc) { best = k; bc = c; bd = g; } }
  const use = best && bc >= opts.accept && bc >= c0 + opts.gain;
  return use ? { k: best, data: bd, conf0: c0, conf: bc, tried } : { k: 0, data: afm, conf0: c0, conf: c0, tried };
}

/* ---------- AFM turned by more than a few degrees ---------- */
// registerRotScale and placeSubFieldRS search only ±3°, and registerRotScale gives up when the match as loaded
// is weak (r < 0.5). When the AFM is remounted it can be turned 5-20°. findRotation(score) takes
// score(deg) -> { confidence, psr } of the match with the AFM turned by deg and searches ±range in steps (refined
// to step/4). Confidence saturates at 1 within a few degrees of the right angle, so the angles are ranked by the
// peak-to-sidelobe ratio (PSR), which keeps rising up to the right angle (dev seed, AFM turned 8°: PSR 11.7 as
// loaded, 30.0 at the right angle; untouched AFM: 30.6 at 0°, at most 21.5 elsewhere). It switches only when the
// best angle's PSR is at least `psrGain` times the PSR as loaded and its confidence is at least `accept`.
export const WIDE_ROT = { range: 20, step: 2.5, accept: 0.25, psrGain: 1.25, strongGain: 2, strongPsr: 10, strongConf: 0.1 };
export function findRotation(score, opts = WIDE_ROT) {
  const s0 = score(0) || { confidence: 0, psr: 0 }, tried = [[0, s0.confidence, s0.psr]];
  let bd = 0, b = s0;
  const at = d => { const q = score(d); if (!q) return; tried.push([d, q.confidence, q.psr]); if (q.psr > b.psr) { b = q; bd = d; } };
  for (let d = -opts.range; d <= opts.range + 1e-9; d += opts.step) if (Math.abs(d) > 1e-9) at(d);
  if (bd) for (const st of [opts.step / 2, opts.step / 4]) { const d0 = bd; at(d0 - st); at(d0 + st); }
  // Or a much sharper peak with a little less confidence (dev seed: AFM turned 8° and shifted 15 µm, so the overlap
  // is small: PSR 4.9 as loaded -> 10.7 at the right angle, confidence 0.23).
  const use = bd && ((b.confidence >= opts.accept && b.psr >= opts.psrGain * s0.psr) || (b.confidence >= opts.strongConf && b.psr >= opts.strongPsr && b.psr >= opts.strongGain * s0.psr));
  return { deg: use ? bd : 0, conf0: s0.confidence, psr0: s0.psr, conf: use ? b.confidence : s0.confidence, psr: use ? b.psr : s0.psr, tried };
}

/* ---------- AFM scan smaller than the SEM field ---------- */
// An AFM scan usually covers a small part of the SEM field (say 20 µm of 60 µm). Given the AFM field
// width, the AFM is shrunk to its size on the grid (m = frac * n px) and its place is found by masked
// normalised cross-correlation of that m x m patch over the whole reference (template matching with
// the true window statistics at every position, Padfield 2012), on band-passed images. Several
// reference features add as sum ncc^2. Returns the shift (dx, dy) of the AFM frame centre from the
// grid centre (the same meaning as a full-field offset), the AFM on the grid with its support mask,
// and a confidence from the peak-to-sidelobe ratio of |ncc|.
// Confidence needs both a clear peak and a strong match: unrelated AFM maps (stress dev seeds 510-525,
// AFM 1/2 to 1/6 of the field) reached PSR 14 at r 0.50, and r 0.78 at PSR 8.4 on a 1/6 field, while
// true pairs had r >= 0.87 and PSR >= 8.9 (one 1/6 miss: r 0.57, PSR 6.1, scored 0).
export const SUBFIELD = { blur: 1, highpass: 8, conf: [7, 6], rConf: [0.6, 0.25] };
export function sampleBilinear(a, u, v, n = N) {
  if (!(u >= 0 && v >= 0 && u <= n - 1 && v <= n - 1)) return NaN;
  const x0 = Math.min(n - 2, Math.floor(u)), y0 = Math.min(n - 2, Math.floor(v)), tx = u - x0, ty = v - y0;
  return (a[y0 * n + x0] * (1 - tx) + a[y0 * n + x0 + 1] * tx) * (1 - ty) + (a[(y0 + 1) * n + x0] * (1 - tx) + a[(y0 + 1) * n + x0 + 1] * tx) * ty;
}
// Patch pixel (x, y) of an mw x mh patch -> AFM grid coordinate, the AFM turned by deg about its centre.
// NaN outside the AFM (the corners of a turned scan).
function _afmCoord(x, y, mw, mh, deg, n) {
  const u = (x + 0.5 - mw / 2) * n / mw, v = (y + 0.5 - mh / 2) * n / mh;
  if (!deg) return [n / 2 - 0.5 + u, n / 2 - 0.5 + v];
  const t = deg * Math.PI / 180, c = Math.cos(t), s = Math.sin(t);
  return [n / 2 - 0.5 + c * u + s * v, n / 2 - 0.5 - s * u + c * v];
}
export function subFieldPatch(afm, frac, fracY = frac, n = N, deg = 0) { // AFM (n x n grid of its own field) shrunk to mw x mh grid px
  const mw = Math.max(8, Math.round(frac * n)), mh = Math.max(8, Math.round(fracY * n)), o = new Float32Array(mw * mh);
  // box-average the AFM down to the patch (it is finer than the grid), then sample
  const k = Math.max(0, Math.floor(0.5 / Math.max(frac, fracY) - 0.5)), b = k ? blur(afm, k, n) : afm;
  for (let y = 0; y < mh; y++) for (let x = 0; x < mw; x++) { const [u, v] = _afmCoord(x, y, mw, mh, deg, n); o[y * mw + x] = sampleBilinear(b, u, v, n); }
  return { patch: o, mw, mh };
}
// Reference spectra for placeSubField, reusable across trial angles and sizes.
export function prepSubRefs(refs, n = N, opts = SUBFIELD) {
  if (refs.prepared) return refs;
  // Section 37: spectra at the grid size, not padded to 2n. placeSubField only uses shifts that keep the patch inside the
  // field (x + q <= n - 1), where a circular correlation never wraps, so the padding bought nothing and cost 4x.
  const out = refs.map((ref, i) => { const g = bandpass(ref, opts.blur, opts.highpass, n), [Gf, G2f] = _nccPad2(g, g.map(v => v * v), n, n); return { G: Gf, G2: G2f, first: i === 0 }; });
  out.prepared = true; return out;
}
export function placeSubField(refs, afm, frac, fracY = frac, n = N, opts = SUBFIELD, deg = 0) {
  const { patch, mw, mh } = subFieldPatch(afm, frac, fracY, n, deg);
  if (mw >= n - 2 || mh >= n - 2) return null;
  const M = n, P = new Float32Array(n * n), T = new Float32Array(n * n); // no padding (section 37, see prepSubRefs)
  let pm = 0, pc = 0; for (const v of patch) if (Number.isFinite(v)) { pm += v; pc++; } pm = pc ? pm / pc : 0;
  // band-pass the patch on its own (in a padded copy, mirrored so its edges do not ring; turned-out corners at the mean)
  const pp = new Float32Array(n * n); for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) { const xx = x % (2 * mw), yy = y % (2 * mh), v = patch[(yy < mh ? yy : 2 * mh - 1 - yy) * mw + (xx < mw ? xx : 2 * mw - 1 - xx)]; pp[y * n + x] = Number.isFinite(v) ? v : pm; }
  const pb = bandpass(pp, opts.blur, Math.min(opts.highpass, Math.floor(Math.min(mw, mh) / 4)), n);
  let s1 = 0, k = 0; for (let y = 0; y < mh; y++) for (let x = 0; x < mw; x++) if (Number.isFinite(patch[y * mw + x])) { P[y * n + x] = pb[y * n + x]; T[y * n + x] = 1; s1 += pb[y * n + x]; k++; }
  const mp = s1 / k; let spp = 0;
  for (let y = 0; y < mh; y++) for (let x = 0; x < mw; x++) if (T[y * n + x]) { P[y * n + x] -= mp; spp += P[y * n + x] ** 2; }
  const [Pf, Tf] = _nccPad2(P, T, n, M), W = (n - mw + 1) * (n - mh + 1), S = new Float64Array((n - mw + 1) * (n - mh + 1));
  let sign0 = null; const RR = prepSubRefs(refs, n, opts), XX = _nccXMany(RR.flatMap(r => [[r.G, Pf], [r.G, Tf], [r.G2, Tf]]), M, n - mh + 1); // only the rows of shifts used (section 38)
  for (const [ri, ref] of RR.entries()) {
    const num = XX[3 * ri], sg = XX[3 * ri + 1], sgg = XX[3 * ri + 2]; // [q] = sum_x patch(x) ref(x + q)
    for (let y0 = 0; y0 <= n - mh; y0++) for (let x0 = 0; x0 <= n - mw; x0++) {
      const q = y0 * M + x0, varg = sgg[q] - sg[q] * sg[q] / k, c = num[q] / Math.sqrt(Math.max(1e-12, spp * varg));
      const j = y0 * (n - mw + 1) + x0; S[j] += c * c; if (sign0 === null) sign0 = []; if (ref.first) sign0[j] = c;
    }
  }
  const Wx = n - mw + 1, Wy = n - mh + 1; let best = -1, bj = 0; for (let j = 0; j < W; j++) if (S[j] > best) { best = S[j]; bj = j; }
  const iy = Math.floor(bj / Wx), ix = bj % Wx, at = (x, y) => S[y * Wx + x];
  const par = (l, c, r) => { const d = l - 2 * c + r; return d < 0 ? Math.max(-0.5, Math.min(0.5, 0.5 * (l - r) / d)) : 0; };
  const fx = ix > 0 && ix < Wx - 1 ? par(at(ix - 1, iy), best, at(ix + 1, iy)) : 0, fy = iy > 0 && iy < Wy - 1 ? par(at(ix, iy - 1), best, at(ix, iy + 1)) : 0;
  let m1 = 0, m2 = 0, c = 0; const ex = Math.max(3, Math.round(0.15 * Math.min(mw, mh)));
  for (let y = 0; y < Wy; y++) for (let x = 0; x < Wx; x++) { if (Math.abs(x - ix) <= ex && Math.abs(y - iy) <= ex) continue; const v = Math.sqrt(at(x, y)); m1 += v; m2 += v * v; c++; }
  const mu = c ? m1 / c : 0, sd = c ? Math.sqrt(Math.max(1e-30, m2 / c - mu * mu)) : 1, psr = c ? (Math.sqrt(best) - mu) / sd : 0;
  const x0 = ix + fx, y0 = iy + fy, dx = x0 + mw / 2 - n / 2, dy = y0 + mh / 2 - n / 2;
  // the AFM on the grid: grid pixel (x, y) -> patch coordinate (x - x0, y - y0) -> AFM grid coordinate
  const aligned = new Float32Array(n * n), mask = new Uint8Array(n * n); let sum = 0, cnt = 0; const tr = deg * Math.PI / 180, ct = Math.cos(tr), st = Math.sin(tr);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const u = (x - x0 + 0.5 - mw / 2) * n / mw, w = (y - y0 + 0.5 - mh / 2) * n / mh; // _afmCoord inlined (section 38)
    const au = deg ? n / 2 - 0.5 + ct * u + st * w : n / 2 - 0.5 + u, av = deg ? n / 2 - 0.5 - st * u + ct * w : n / 2 - 0.5 + w, v = sampleBilinear(afm, au, av, n);
    if (Number.isFinite(v)) { aligned[y * n + x] = v; mask[y * n + x] = 1; sum += v; cnt++; }
  }
  const mean = cnt ? sum / cnt : 0; for (let i = 0; i < n * n; i++) if (!mask[i]) aligned[i] = mean;
  // keep 2 px clear of the support edge for fits
  const inner = new Uint8Array(n * n); for (let y = 2; y < n - 2; y++) for (let x = 2; x < n - 2; x++) { const i = y * n + x; inner[i] = mask[i] && mask[i - 2] && mask[i + 2] && mask[i - 2 * n] && mask[i + 2 * n] ? 1 : 0; }
  const [p0, span] = opts.conf, [r0, rspan] = opts.rConf, r = Math.sqrt(best / refs.length), cl = v => Math.max(0, Math.min(1, v));
  return { dx, dy, x0, y0, mw, mh, deg, frac, fracY, psr, peak: best, r, inverted: sign0 ? sign0[bj] < 0 : false,
    confidence: Math.min(cl((psr - p0) / span), cl((r - r0) / rspan)), aligned, mask: inner, support: mask };
}

// The stated AFM field width can be a few % off (scanner calibration), and the sample is often turned
// by a few degrees between the instruments. placeSubFieldRS searches turn (±SUBFIELD_RS.deg) and size
// (±SUBFIELD_RS.scale) on a coarse grid, then refines; the result is kept only when it raises the match r
// by at least minGain over the plain placement. Two extra free parameters raise r by chance more on a
// small patch, so the gain needed grows as 1/size below a third of the field (a 1/6 scan once took a 5 %
// size change for +0.025), and the search is skipped when the plain placement has no confidence.
export const SUBFIELD_RS = { deg: 3, scale: 0.05, minGain: 0.02, refFrac: 1 / 3, psrOk: 12 };
export function placeSubFieldRS(refs, afm, frac, fracY = frac, n = N, opts = SUBFIELD_RS, deg0 = 0) {
  const R = prepSubRefs(refs, n), at = (d, s) => placeSubField(R, afm, frac * s, fracY * s, n, SUBFIELD, deg0 + d);
  const base = at(0, 1); if (!base) return null;
  // skipped when the plain placement is not a match at all; a clearly sharp peak (PSR >= SUBFIELD_DETECT.minPsr, the
  // noisy and single-BSD scans of section 17) counts as a match even when the confidence is 0
  if (!(base.confidence > 0) && !(opts.psrOk && base.psr >= opts.psrOk)) return { ...base, scale: 1, rsUsed: false, r0: base.r };
  const minGain = opts.minGain * Math.max(1, opts.refFrac / Math.min(frac, fracY));
  let best = base, bs = 1, bd = 0;
  const tryAt = (d, s) => { if (Math.abs(d) > opts.deg + 1e-9 || Math.abs(s - 1) > opts.scale + 1e-9) return; const p = at(d, s); if (p && p.r > best.r) { best = p; bs = s; bd = d; } };
  for (const d of [-opts.deg, -opts.deg / 2, 0, opts.deg / 2, opts.deg]) for (const s of [1 - opts.scale, 1, 1 + opts.scale]) if (d || s !== 1) tryAt(d, s);
  for (const step of [opts.deg / 4, opts.deg / 8]) { const d0 = bd, s0 = bs; tryAt(d0 - step, s0); tryAt(d0 + step, s0); }
  for (const step of [opts.scale / 2, opts.scale / 4]) { const d0 = bd, s0 = bs; tryAt(d0, s0 - step); tryAt(d0, s0 + step); }
  const used = best !== base && best.r - base.r >= minGain;
  return used ? { ...best, scale: bs, rsUsed: true, r0: base.r } : { ...base, scale: 1, rsUsed: false, r0: base.r, rBest: best.r };
}

// AFM field width not given, and the AFM does not match the whole field: try it as a smaller scan.
// Widths from 90 % down to 15 % of the field on a log grid 7 % apart (an 8-10 % size error already lost the
// match on one test set), then refined around the best (±4 %, ±2 %); the best is ranked by confidence, then by match r. Only a result with confidence >=
// SUBFIELD_DETECT.minConf is used. Dev seeds: unrelated AFM maps (24 pairs, full field to 1/4 scans)
// reached at most 0.03 after the size search; true 1/3 scans on noisy BSD (quadrant noise 0.4) 0.20-0.42,
// clean ones 0.91-1.
export const SUBFIELD_DETECT = { fracs: Array.from({ length: 25 }, (_, i) => 0.9 * 0.93 ** i).filter(f => f >= 0.15), minConf: 0.15, minPsr: 12, minPsrStable: 11, stablePsr: 9, stablePx: 3, rRefine: true, rRefineConf: [0.7, 1.12], minRPsr: 0.15 };
export function detectSubField(refs, afm, aspectY = 1, n = N, opts = SUBFIELD_DETECT, deg = 0) {
  const R = prepSubRefs(refs, n), tried = [];
  const at = f => { const p = placeSubField(R, afm, f, Math.min(0.97, f * aspectY), n, SUBFIELD, deg); if (p) tried.push({ f, p }); return p; };
  const better = (a, b) => !b || a.confidence > b.confidence + 1e-9 || (Math.abs(a.confidence - b.confidence) <= 1e-9 && a.r > b.r);
  let best = null, bf = 0; const grid = [];
  for (const f of opts.fracs) { const p = at(f); grid.push(p); if (p && better(p, best)) { best = p; bf = f; } }
  if (!best) return null;
  for (const step of [0.04, 0.02]) { const f0 = bf; for (const f of [f0 * (1 - step), f0 * (1 + step)]) { if (f >= 0.97) continue; const p = at(f); if (p && better(p, best)) { best = p; bf = f; } } }
  // Section 27: a confident width must be backed by a neighbouring grid width (at least 4 % wider or narrower) that puts the scan within
  // stablePx of the same place and is confident too. True scans from 1/2 down to 1/6 of the field always had one
  // (confidence >= 0.56); an AFM map of another sample matched at 17 % of the field with confidence 0.19, and its
  // neighbours at the same place had confidence 0.
  const nbOf = f => { let lo = -1, hi = -1; opts.fracs.forEach((g, k) => { if (g < f * 0.96 && (lo < 0 || g > opts.fracs[lo])) lo = k; if (g > f * 1.04 && (hi < 0 || g < opts.fracs[hi])) hi = k; }); return [lo, hi].filter(k => k >= 0).map(k => grid[k]); };
  const confStable = !opts.stablePx || nbOf(bf).some(q => q && q.confidence >= opts.minConf && Math.hypot(q.dx - best.dx, q.dy - best.dy) <= opts.stablePx);
  if (best.confidence >= opts.minConf && confStable) {
    // Section 28: confidence is capped by the PSR, and the PSR keeps rising with the patch size, so the most confident
    // width runs 7-33 % too wide on small scans (1/6 of the field: 0.18-0.22 for 0.167, misplaced by 2-3 px). The
    // match r peaks at the true width (0.1625-0.17 on the same inputs). So refine the width by r from 70 % to 112 % of
    // it in 2.5 % steps, then 1.25 % and 0.6 %, keeping only widths still confident that put the scan near the same place.
    let rp = best, rf = bf;
    if (opts.rRefineConf) {
      const lim = Math.max(opts.stablePx, 0.2 * best.mw), ok = p => p && p.confidence >= opts.minConf && Math.hypot(p.dx - best.dx, p.dy - best.dy) <= lim;
      for (let k = opts.rRefineConf[0]; k <= opts.rRefineConf[1] + 1e-9; k += 0.025) { const f = bf * k; if (Math.abs(k - 1) < 1e-9 || f >= 0.97 || f < 0.1) continue; const p = at(f); if (ok(p) && p.r > rp.r) { rp = p; rf = f; } }
      for (const st of [0.0125, 0.00625]) { const f0 = rf; for (const f of [f0 * (1 - st), f0 * (1 + st)]) { if (f >= 0.97) continue; const p = at(f); if (ok(p) && p.r > rp.r) { rp = p; rf = f; } } }
    }
    return { ...rp, frac: rf, accepted: true, tried: tried.length };
  }
  // Fallback for noisy or single-BSD references: confidence also needs match r >= 0.6, but r rises for any small
  // patch (AFM maps of another sample: r 0.42-0.46 at 15 % of the field) while staying 0.47-0.69 at the true size of a
  // noisy-BSD or single-BSD 1/3 scan. The peak sharpness separates them better: PSR 12.9-19.5 at the true size;
  // AFM maps of another sample reached at most 10.2 (24 pairs with clean, noisy and single-BSD references, dev seeds;
  // a first bar of 10 let that one through). So the sharpest width is used if its PSR is at least minPsr (12).
  // Not used inside detectSubFieldRot: trying 10 angles, unrelated maps reached PSR 11.7 there.
  // Section 27: the sharpest width must also be stable. A neighbouring width of the grid (7 % apart) has to put the
  // scan within stablePx of the same place with PSR >= stablePsr. A true scan's match drifts slowly with width; a
  // chance peak of an unrelated map does not (48 more unrelated pairs: PSR up to 12.5 at one width, which the bar of
  // 12 alone accepted, but no stable neighbour above 9.3). With that check the bar drops to minPsrStable (10):
  // single-BSD 1/3 scans with PSR 10.5-11.9 at the true width are no longer lost.
  // Section 29: AFM maps of another sample that were turned (not tested in section 27) reached PSR 10.4 and 10.8 with a
  // stable neighbour and were accepted at 10, so the bar is now 11 (the single-BSD scan section 27 recovered: 11.5).
  let gi = -1; grid.forEach((p, k) => { if (p && (gi < 0 || p.psr > grid[gi].psr)) gi = k; });
  const sp0 = gi >= 0 ? grid[gi] : null;
  const stable = sp0 && [grid[gi - 1], grid[gi + 1]].some(q => q && q.psr >= opts.stablePsr && Math.hypot(q.dx - sp0.dx, q.dy - sp0.dy) <= opts.stablePx);
  if (!(sp0 && opts.minPsr && sp0.psr >= opts.minPsrStable && stable)) return { ...best, frac: bf, accepted: false, tried: tried.length };
  let sp = sp0, sf = opts.fracs[gi]; const bar = Math.min(opts.minPsr, sp0.psr);
  for (const step of [0.04, 0.02]) { const f0 = sf; for (const f of [f0 * (1 - step), f0 * (1 + step)]) { if (f >= 0.97) continue; const p = at(f); if (p && p.psr > sp.psr) { sp = p; sf = f; } } }
  // PSR is flat within a few % of the true width; the match r peaks there more sharply (dev seeds, single-BSD 1/3
  // scans: r 0.414-0.482 at 0.333-0.335 of the field, 0.36-0.44 at 0.35). So refine the width locally by r (±12 %),
  // keeping only widths whose peak is still clearly sharp.
  let rp = sp, rf = sf;
  if (opts.rRefine) for (const k of [0.88, 0.92, 0.96, 1.04, 1.08, 1.12, 0]) {
    if (k === 0) { for (const st of [0.02, 0.01]) { const f0 = rf; for (const f of [f0 * (1 - st), f0 * (1 + st)]) { if (f >= 0.97) continue; const p = at(f); if (p && p.psr >= bar && p.r > rp.r) { rp = p; rf = f; } } } break; }
    const f = sf * k; if (f >= 0.97 || f < 0.1) continue; const p = at(f); if (p && p.psr >= bar && p.r > rp.r) { rp = p; rf = f; } }
  // Section 36: with 60 unrelated AFM maps (8 pairings) one was accepted here at 0 deg: PSR 12.8 at 80 % of the field,
  // but match r 0.085. True matches accepted by this route had r 0.23-0.56 (72 single-BSD scans, 8 seeds), so a sharp
  // peak with almost no likeness is refused.
  return { ...rp, frac: rf, accepted: !(opts.minRPsr && rp.r < opts.minRPsr), byPsr: true, tried: tried.length };
}

// Width blank and the scan also turned (sections 13 and 15 together). detectSubField assumes no turn, and a full
// width search at every angle would take about a minute. So: a coarse search over turn (±20° in 4° steps) and width
// (90 % to 15 % in 15 % steps), ranked by PSR, which unlike confidence still rises when the size or angle is a little
// off; then the full width search at the best angle and a turn refinement (±2°, ±1°, ±0.5°) at that width.
// Used only when detectSubField at 0° is not accepted.
// Section 29: on noisy or single-BSD references the confidence stays near 0, so when the confidence route finds
// nothing, the sharp-peak route of section 17 (with section 27's neighbour-width check) is also tried here, with one more check for the extra free turn: a turn
// half a coarse step (2°) either way must put the scan within stablePx of the same place with PSR >= angStablePsr.
// Before that the coarse turn is refined by PSR at the coarse width (±2°, ±1°), and after, the turn at the found width.
// Bars from 30 AFM maps of another sample (turned 1/2-1/4 scans against single-BSD, noisy and clean references):
// against a BSD height reference chance peaks with stable neighbours reached PSR 10.8, true noisy-BSD scans turned 6°
// and -10° at least 11.9 at the search stage, so the bar is 11; against a single BSD image (phase + boundary reference)
// chance peaks reached 11.5 while true turned scans gave 11.1-11.5, and a turned result once beat a correct 0° match
// of an unturned scan; the route is off there (0). A turned result from this route never replaces a 0° match.
// 20 more unrelated maps against BSD height: one reached 11.6 after the final turn refine (at 21.5°, outside the
// range searched) while true noisy turned scans reach 12.6-16.8 there, hence rotFinalPsr 12 and the range check.
export const SUBFIELD_DETECT_ROT = { range: 20, step: 4, fracs: Array.from({ length: 12 }, (_, i) => 0.9 * 0.85 ** i).filter(f => f >= 0.15), psrRoute: true, rotMinPsr: [11, 0], rotFinalPsr: 12, angStablePsr: 9, split: { psr: 11, px: 4, need: 2, psrN: 17 }, splitFit: { on: true, loose: 12, px: 3, need: 2, fr: 0.25, move: 6 } };
// Quarter check (section 34): each quarter of the AFM scan, in its own frame, is placed on its own over the whole field and
// must land where the candidate puts it (its centre turned by the candidate's angle and scaled by its width). A true match
// puts 2-3 of 4 quarters within 4 px; a chance peak of an unrelated map puts each quarter anywhere (dev: at most 1 of 4).
export function subFieldQuarters(refs, afm, d, n = N, opts = SUBFIELD_DETECT_ROT.split) {
  const R = prepSubRefs(refs, n), h = n / 2, t = (d.deg || 0) * Math.PI / 180, c = Math.cos(t), s = Math.sin(t), fy = d.fracY || d.frac, out = [], land = [], qinfo = [];
  for (const [qx, qy] of [[0, 0], [1, 0], [0, 1], [1, 1]]) {
    const a = new Float32Array(n * n);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) a[y * n + x] = sampleBilinear(afm, Math.min(n - 1, Math.max(0, qx * h - 0.5 + (x + 0.5) * h / n)), Math.min(n - 1, Math.max(0, qy * h - 0.5 + (y + 0.5) * h / n)), n);
    const uo = qx * h + h / 2 - n / 2, vo = qy * h + h / 2 - n / 2, ex = d.dx + (c * uo - s * vo) * d.frac, ey = d.dy + (s * uo + c * vo) * fy; // _afmCoord inverted
    const q = placeSubField(R, a, d.frac / 2, fy / 2, n, SUBFIELD, d.deg || 0); out.push(q ? Math.hypot(q.dx - ex, q.dy - ey) : Infinity);
    land.push(q ? [q.dx, q.dy, c * uo - s * vo, (s * uo + c * vo) * fy / d.frac] : null); qinfo.push(q ? [+q.psr.toFixed(1), +q.r.toFixed(3), +q.confidence.toFixed(2)] : null);
  }
  return { dists: out, land, qinfo, hits: out.filter(v => v <= opts.px).length, ok: out.filter(v => v <= opts.px).length >= opts.need };
}
// Section 36: on small scans (1/4 of the field) a width 15-20 % off moves the quarters' expected places by 3 px and more,
// so a true match fails the fixed 4 px test. The landings themselves measure the width: fit the centre and width
// (q = centre + width * w_k, the turn kept) to the quarters within `loose` px, keep those within `px` of the fit, and
// accept with at least `need` of them, the width within `fr` of the candidate's and the centre within `move` px.
export function quartersFit(qc, d, opts = SUBFIELD_DETECT_ROT.splitFit) {
  let use = qc.land.map((l, k) => l && qc.dists[k] <= opts.loose ? l : null).filter(Boolean);
  for (let it = 0; it < 2; it++) {
    if (use.length < opts.need) return null;
    // least squares in (cx, cy, S): qx = cx + S*wx, qy = cy + S*wy
    const m = use.length; let swx = 0, swy = 0, sqx = 0, sqy = 0, sww = 0, swq = 0;
    for (const [qx, qy, wx, wy] of use) { swx += wx; swy += wy; sqx += qx; sqy += qy; sww += wx * wx + wy * wy; swq += wx * qx + wy * qy; }
    const den = sww - (swx * swx + swy * swy) / m; if (!(Math.abs(den) > 1e-9)) return null;
    const S = (swq - (swx * sqx + swy * sqy) / m) / den, cx = (sqx - S * swx) / m, cy = (sqy - S * swy) / m;
    const res = use.map(([qx, qy, wx, wy]) => Math.hypot(qx - cx - S * wx, qy - cy - S * wy));
    const keep = use.filter((_, k) => res[k] <= opts.px);
    if (keep.length === use.length || it === 1) {
      const ok = keep.length >= opts.need && Math.abs(S / d.frac - 1) <= opts.fr && Math.hypot(cx - d.dx, cy - d.dy) <= opts.move;
      return ok ? { frac: S, fracY: S * ((d.fracY || d.frac) / d.frac), dx: cx, dy: cy, n: keep.length } : null;
    }
    use = keep;
  }
  return null;
}
export function detectSubFieldRot(refs, afm, aspectY = 1, n = N, opts = SUBFIELD_DETECT_ROT) {
  const R = prepSubRefs(refs, n), at = (f, d) => placeSubField(R, afm, f, Math.min(0.97, f * aspectY), n, SUBFIELD, d);
  const rotBar = opts.rotMinPsr ? opts.rotMinPsr[R.length > 1 ? 1 : 0] : 0; // [BSD height reference, phase + boundary reference]
  let bp = null, bd = 0, bf = 0;
  for (let d = -opts.range; d <= opts.range + 1e-9; d += opts.step) { if (Math.abs(d) < 1e-9) continue;
    for (const f of opts.fracs) { const p = at(f, d); if (p && (!bp || p.psr > bp.psr)) { bp = p; bd = d; bf = f; } } }
  if (!bp) return null;
  // 1) confidence route (unchanged since section 23): kept first, it gives the best turn on clean data
  let best = detectSubField(R, afm, aspectY, n, { ...SUBFIELD_DETECT, minPsr: 0 }, bd);
  if (!best) return null;
  for (const st of [opts.step / 2, opts.step / 4, opts.step / 8]) { const d0 = best.deg;
    for (const d of [d0 - st, d0 + st]) { const p = at(best.frac, d);
      if (p && (p.confidence > best.confidence + 1e-9 || (Math.abs(p.confidence - best.confidence) <= 1e-9 && p.r > best.r))) best = { ...best, ...p, frac: best.frac }; } }
  const conf = { ...best, accepted: best.confidence >= SUBFIELD_DETECT.minConf };
  const single = !rotBar && opts.split && R.length > 1; // phase + boundary references: a single BSD image (section 34)
  if (conf.accepted || !opts.psrRoute || (!rotBar && !single)) return conf;
  if (single) { // the PSR alone cannot tell a true single-BSD match from a chance one (both 10.5-11.5, section 29): the quarter check decides
    for (const st of [opts.step / 2, opts.step / 4]) { const d0 = bd; for (const d of [d0 - st, d0 + st]) { if (Math.abs(d) < 1e-9) continue; const p = at(bf, d); if (p && p.psr > bp.psr) { bp = p; bd = d; } } }
    let q = detectSubField(R, afm, aspectY, n, { ...SUBFIELD_DETECT, minPsr: opts.split.psr, minPsrStable: opts.split.psr }, bd);
    const cands = [];
    if (q && q.byPsr && q.accepted) { for (const st of [opts.step / 2, opts.step / 4, opts.step / 8]) { const d0 = q.deg; for (const d of [d0 - st, d0 + st]) { const p = at(q.frac, d); if (p && p.psr > q.psr) q = { ...q, ...p, frac: q.frac }; } } cands.push(q); }
    cands.push(conf);
    // every candidate is checked first (no early exit), then accepted in order: the plain quarter test, then the width fit
    const tried = cands.filter(cd => Math.abs(cd.deg) <= opts.range + 1e-9).map(cd => { const qc = subFieldQuarters(R, afm, cd, n, opts.split);
      return { dx: cd.dx, dy: cd.dy, deg: cd.deg, frac: cd.frac, fracY: cd.fracY, psr: cd.psr, dists: qc.dists, land: qc.land, qinfo: qc.qinfo, ok: qc.ok, full: cd }; });
    // Section 36: the quarter check alone let 2 of 60 unrelated maps through (8 pairings instead of 6), and one true
    // 1/4 scan was placed 16.5 deg off. The peak sharpness scaled by scan size (PSR / sqrt(width)) separates them: wrong
    // placements 15.5-16.5, true placements 17.7-39.8 (72 single-BSD scans). Unrelated maps also reached 17.9-20.9,
    // but never with the quarters agreeing, so both must hold.
    const sharp = cd => !(opts.split.psrN > 0) || cd.psr / Math.sqrt(cd.frac) >= opts.split.psrN;
    for (const t of tried) if (t.ok && sharp(t)) return { ...t.full, accepted: true, byPsr: true, bySplit: true, quarters: t.dists, splitTried: tried }; // byPsr: never replaces a match already accepted at 0 deg
    if (opts.splitFit?.on) for (const t of tried) { const ft = quartersFit({ dists: t.dists, land: t.land }, t, opts.splitFit); t.fit = ft;
      if (ft && sharp(t)) return { ...t.full, frac: ft.frac, fracY: ft.fracY, accepted: true, byPsr: true, bySplit: true, byFit: true, quarters: t.dists, splitTried: tried }; }
    return { ...conf, quarters: null, splitTried: tried };
  }
  // 2) PSR route (section 29): noisy BSD height, where the confidence measure fails
  for (const st of [opts.step / 2, opts.step / 4]) { const d0 = bd; for (const d of [d0 - st, d0 + st]) { if (Math.abs(d) < 1e-9) continue; const p = at(bf, d); if (p && p.psr > bp.psr) { bp = p; bd = d; } } }
  let q = detectSubField(R, afm, aspectY, n, { ...SUBFIELD_DETECT, minPsr: rotBar, minPsrStable: rotBar }, bd);
  if (!q || !q.byPsr || !q.accepted) return conf;
  for (const st of [opts.step / 2, opts.step / 4, opts.step / 8]) { const d0 = q.deg;
    for (const d of [d0 - st, d0 + st]) { const p = at(q.frac, d); if (p && p.psr > q.psr) q = { ...q, ...p, frac: q.frac }; } }
  const angStable = [q.deg - opts.step / 2, q.deg + opts.step / 2].some(d => { const r = at(q.frac, d); return r && r.psr >= opts.angStablePsr && Math.hypot(r.dx - q.dx, r.dy - q.dy) <= SUBFIELD_DETECT.stablePx; });
  // after the turn refine: true noisy turned scans PSR 12.6-16.8; an unrelated map reached 11.6 at 21.5 deg, outside
  // the range searched (section 29), so both the final PSR and the turn must be in bounds
  return { ...q, accepted: angStable && q.psr >= opts.rotFinalPsr && Math.abs(q.deg) <= opts.range + 1e-9, byPsr: true };
}

/* ---------- BSD photometric stereo ---------- */
// Registration settings per channel type, tuned on 30 generated phantoms (noise, weak contrast, Z leak,
// low EDS counts, no quadrants) and checked on the 8 published sets and 16 unseen "surprise" phantoms
// (tools: docs/WORKBENCH_TUNING.md). EDS counts are shot-noise limited: a 2 px pre-blur with milder
// whitening raised the EDS offset score 0.938 -> 0.949 on the tuning phantoms (worst 0.56 -> 0.80).
export const REG_OPTS = { EDS: { blur: 2, whiten: 0.35 }, AFM: { blur: 2, whiten: 0.5 } };
// AFM against a composition-only image (one BSD image, no SE, no quadrants): the shared signal is
// weak and edge-like, and full whitening (pure phase correlation) was the most accurate option
// (stress dev sets: mean error 31 px worst / 1.2 px typical -> 0.8 px, max 1.1 px). Its confidence
// is taken from the same settings: true pairs PSR 9-14, unrelated pairs 5-8.
export const REG_OPTS_AFM_COMP = { blur: 1, whiten: 1 };

/* ---------- masked normalised cross-correlation (Padfield, IEEE TIP 2012) ---------- */
// Correlation over the true overlap of the two images at every shift, with no taper window: the
// Hann window of phaseCorrelate throws away structure near the border, which broke the EDS offset
// when only a few grains carry the contrast (stress "few Zn": 5 of 20 dev sets off by 1-29 px).
// Images are band-passed first (blur `blur`, minus a `highpass` box blur), so slow shading and AFM
// relief do not dominate. Several reference features can be combined: the score is sum_k ncc_k^2
// (a multi-template matched filter), used for AFM vs a composition-only image, where the AFM sees
// both the phase step and the relief at phase boundaries.
export function bandpass(a, b = 1, hp = 16, n = N) {
  const f = b ? blur(a, b, n) : a; if (!hp) return f;
  const l = blur(f, hp, n), o = new Float32Array(n * n); for (let i = 0; i < n * n; i++) o[i] = f[i] - l[i]; return o;
}
export function edgeMap(a, b = 1, n = N) { const { gx, gy } = gradient(blur(a, b, n), n); return gx.map((v, i) => Math.hypot(v, gy[i])); }
const _nccPad = (a, n) => { const M = 2 * n, re = new Float64Array(M * M), im = new Float64Array(M * M);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) re[y * M + x] = a[y * n + x]; _fft2Rows(re, im, false, M, n); return [re, im]; };
const _nccX = (A, B, M) => { const re = new Float64Array(M * M), im = new Float64Array(M * M);
  for (let k = 0; k < M * M; k++) { re[k] = A[0][k] * B[0][k] + A[1][k] * B[1][k]; im[k] = A[1][k] * B[0][k] - A[0][k] * B[1][k]; } fft2(re, im, true, M); return re; };
// Section 37: two real images padded at once (a + i b), split by symmetry: half the forward transforms.
const _nccPad2 = (a, b, n, M = 2 * n) => { const re = new Float64Array(M * M), im = new Float64Array(M * M);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) { re[y * M + x] = a[y * n + x]; im[y * M + x] = b[y * n + x]; } _fft2Rows(re, im, false, M, n);
  const Ar = new Float64Array(M * M), Ai = new Float64Array(M * M), Br = new Float64Array(M * M), Bi = new Float64Array(M * M);
  for (let ky = 0; ky < M; ky++) { const my = ((M - ky) % M) * M; for (let kx = 0; kx < M; kx++) { const k = ky * M + kx, m = my + (M - kx) % M, a1 = re[k], b1 = im[k], c1 = re[m], d1 = im[m];
    Ar[k] = (a1 + c1) / 2; Ai[k] = (b1 - d1) / 2; Br[k] = (b1 + d1) / 2; Bi[k] = (c1 - a1) / 2; } }
  return [[Ar, Ai], [Br, Bi]]; };
// Section 37: correlations X_j = A_j * conj(B_j), two per inverse transform (real results: x + i y), and only the
// first n rows of the padded result (the shifts used) are transformed.
const _nccXMany = (pairs, M, n) => { const out = [];
  for (let j = 0; j < pairs.length; j += 2) { const [A, B] = pairs[j], [C2, D] = pairs[j + 1] || [null, null], re = new Float64Array(M * M), im = new Float64Array(M * M);
    for (let k = 0; k < M * M; k++) { const xr = A[0][k] * B[0][k] + A[1][k] * B[1][k], xi = A[1][k] * B[0][k] - A[0][k] * B[1][k];
      if (C2) { const yr = C2[0][k] * D[0][k] + C2[1][k] * D[1][k], yi = C2[1][k] * D[0][k] - C2[0][k] * D[1][k]; re[k] = xr - yi; im[k] = xi + yr; } else { re[k] = xr; im[k] = xi; } }
    _fft2Rows(re, im, true, M, n); out.push(re); if (C2) out.push(im); } // n: the first n rows, or a list of rows
  return out; };
// ncc of f against g moved by (sx, sy), |sx|,|sy| <= maxS, NaN where the overlap is < minOv of the image
// Section 38: the masked NCC surfaces of several features against one image, sharing what they have in common: the
// all-ones window's spectrum and overlap are fixed per grid size (cached), the moving image's two spectra are taken
// once, real images are transformed in pairs, and of each inverse transform only the rows of the shifts read
// (|shift| <= maxS) are computed. Same formula and sums as before; only the transform bookkeeping changed.
const _onesCache = new Map();
function _nccOnes(n) { let c = _onesCache.get(n); if (c) return c; const M = 2 * n, O = _nccPad(new Float64Array(n * n).fill(1), n); c = { O, ov: _nccX(O, O, M) }; _onesCache.set(n, c); return c; }
function _nccSurfMany(fs, g, maxS, minOv, n) {
  const M = 2 * n, sq = a => a.map(v => v * v), { O, ov } = _nccOnes(n), rows = [];
  for (let y = 0; y <= maxS; y++) rows.push(y); for (let y = M - maxS; y < M; y++) if (y > maxS) rows.push(y);
  const [G, G2] = _nccPad2(g, sq(g), n), pairs = [[O, G], [O, G2]];
  for (const f of fs) { const [F, F2] = _nccPad2(f, sq(f), n); pairs.push([F, O], [F2, O], [F, G]); }
  const XX = _nccXMany(pairs, M, rows), Sg = XX[0], Sgg = XX[1], W = 2 * maxS + 1;
  return fs.map((_, j) => { const Sf = XX[2 + 3 * j], Sff = XX[3 + 3 * j], Sfg = XX[4 + 3 * j], out = new Float64Array(W * W).fill(NaN);
    for (let sy = -maxS; sy <= maxS; sy++) for (let sx = -maxS; sx <= maxS; sx++) {
      const k = ((sy + M) % M) * M + ((sx + M) % M), o = ov[k]; if (o < minOv * n * n) continue;
      out[(sy + maxS) * W + sx + maxS] = (Sfg[k] - Sf[k] * Sg[k] / o) / Math.sqrt(Math.max(1e-12, (Sff[k] - Sf[k] ** 2 / o) * (Sgg[k] - Sg[k] ** 2 / o)));
    }
    return out; });
}
export function nccSurface(f, g, maxS = 64, minOv = 0.5, n = N) { return _nccSurfMany([f], g, maxS, minOv, n)[0]; }
// opts: blur, highpass, maxShift, minOverlap, conf: [psr0, span] -> confidence = (PSR - psr0) / span
export function nccRegister(feats, mov, opts = {}, n = N) {
  const maxS = opts.maxShift ?? 64, W = 2 * maxS + 1, b = opts.blur ?? 1, hp = opts.highpass ?? 16;
  const g = bandpass(mov, b, hp, n), S = new Float64Array(W * W); let first = null;
  for (const s of _nccSurfMany(feats.map(f => bandpass(f, b, hp, n)), g, maxS, opts.minOverlap ?? 0.5, n)) { first ||= s;
    for (let k = 0; k < W * W; k++) S[k] += Number.isFinite(s[k]) ? s[k] * s[k] : 0; }
  let best = -1, bk = 0; for (let k = 0; k < W * W; k++) if (S[k] > best) { best = S[k]; bk = k; }
  const iy = Math.floor(bk / W), ix = bk % W, at = (x, y) => S[y * W + x];
  const par = (l, c, r) => { const d = l - 2 * c + r; return d < 0 ? Math.max(-0.5, Math.min(0.5, 0.5 * (l - r) / d)) : 0; };
  const fx = ix > 0 && ix < W - 1 ? par(at(ix - 1, iy), best, at(ix + 1, iy)) : 0, fy = iy > 0 && iy < W - 1 ? par(at(ix, iy - 1), best, at(ix, iy + 1)) : 0;
  // peak-to-sidelobe ratio on sqrt(score) (= |ncc| for one feature): on the squared score unrelated
  // pairs reached PSR 29 against 23 for the weakest true pair
  let s1 = 0, s2 = 0, c = 0;
  for (let y = 0; y < W; y++) for (let x = 0; x < W; x++) { if (Math.abs(x - ix) <= 5 && Math.abs(y - iy) <= 5) continue; const v = Math.sqrt(at(x, y)); if (!v) continue; s1 += v; s2 += v * v; c++; }
  const mu = s1 / c, sd = Math.sqrt(Math.max(1e-30, s2 / c - mu * mu)), psr = (Math.sqrt(best) - mu) / sd;
  const dx = ix - maxS + fx, dy = iy - maxS + fy, [p0, span] = opts.conf || [0, 1];
  const r = Math.abs(pearson(feats[0], shiftImage(mov, dx, dy, n), interiorMask(dx, dy, n)));
  return { dx, dy, psr, peak: best, confidence: Math.max(0, Math.min(1, (psr - p0) / span)), inverted: first[bk] < 0, r, edge: ix === 0 || iy === 0 || ix === W - 1 || iy === W - 1 };
}
// EDS map vs BSD composition. Stress dev sets (20 seeds each): few Zn grains 2.44 px mean error
// (5 failures) -> 0.17 px (0); EDS at 5 % of the counts 0.41 -> 0.24 px; clean 0.05 -> 0.07 px.
// Confidence (PSR on |ncc|): true pairs PSR >= 8.8 (median 19), unrelated pairs <= 10.2 (95 % below 6.8).
export const EDS_NCC = { blur: 1, highpass: 16, maxShift: 64, conf: [8, 10] };
// AFM vs a composition-only image (no BSD height, no SE): features = phase image and its boundary
// map. Stress dev sets: 0.98 px mean error (8 of 20 > 1 px) -> 0.08 px (0); true pairs PSR >= 28,
// unrelated pairs <= 7.1.
export const AFM_COMP_NCC = { blur: 1, highpass: 8, maxShift: 64, conf: [8, 12] };
// The windowed phase correlation is also run. Unless the signal is very weak (|ncc| < EDS_STRONG)
// it is the more precise of the two (clean dev sets 0.052 vs 0.067 px; published noisy 0.095 vs
// 0.145 px, polymer 0.023 vs 0.082 px), so its offset is kept when the two agree within 1 px. On the
// dev sets any switch-over from 0.35 to 0.5 scored the same (EDS at 5 % counts: |ncc| 0.23-0.31,
// where masked NCC wins 0.24 vs 0.41 px). It is also kept when it is confident about an offset
// outside the masked-NCC search window.
export const EDS_STRONG = 0.4;
export function registerEDS(comp, eds, n = N) {
  const a = nccRegister([comp], eds, EDS_NCC, n), old = registerChannel(comp, eds, REG_OPTS.EDS, n);
  if (old.confidence >= 0.25 && Math.max(Math.abs(old.dx), Math.abs(old.dy)) > EDS_NCC.maxShift - 1) return { ...old, method: 'phase correlation (outside the masked search window)' };
  if (Math.sqrt(a.peak) >= EDS_STRONG && Math.hypot(a.dx - old.dx, a.dy - old.dy) < 1) return { ...a, dx: old.dx, dy: old.dy, r: old.r, method: 'phase correlation (strong signal, masked NCC agrees)' };
  return { ...a, method: 'masked NCC' };
}
export function registerAFMComp(comp, afm, n = N) {
  return { ...nccRegister([comp, edgeMap(comp, 1, n)], afm, AFM_COMP_NCC, n), method: 'masked NCC on phase + boundaries' };
}
// The quadrant slopes carry detector noise that integration turns into height noise: a 1 px box
// smoothing of the slopes raised BSD height r 0.990 -> 0.996 on the tuning phantoms.
export const SLOPE_SMOOTH = 1;
// Per-pixel noise of an image (Immerkaer 1996: Laplacian-difference mask, mean absolute value).
export function noiseSigma(a, n = N) {
  let s = 0, m = 0;
  for (let y = 1; y < n - 1; y++) for (let x = 1; x < n - 1; x++) {
    const i = y * n + x, v = a[i - n - 1] - 2 * a[i - n] + a[i - n + 1] - 2 * a[i - 1] + 4 * a[i] - 2 * a[i + 1] + a[i + n - 1] - 2 * a[i + n] + a[i + n + 1];
    if (Number.isFinite(v)) { s += Math.abs(v); m++; }
  }
  return m ? Math.sqrt(Math.PI / 2) * s / (6 * m) : 0;
}
// Very noisy BSD (18 Dec 2026). (A - C) / (A + C) explodes where noise drives A + C towards zero,
// so the denominator is floored at a quarter of its median; and when the estimated per-pixel
// signal-to-noise of the slopes is below NOISY_SNR the quadrants are blurred first (1 px, or
// 2 px below 0.1). Stress phantoms (tools/workbench_stress.html, test seeds): clean unchanged;
// quadrant noise 0.4 / 0.7 / 1.0: BSD height r 0.66 / 0.02 / -0.13 -> 0.80 / 0.70 / 0.60. docs/WORKBENCH_STRESS.md s.7.
export const NOISY_SNR = 1;
export function bsdRatios(A, B, C, D, n = N) {
  const sx = new Float32Array(n * n), sy = new Float32Array(n * n), ac = new Float32Array(n * n), bd = new Float32Array(n * n);
  for (let k = 0; k < n * n; k++) { ac[k] = A[k] + C[k]; bd[k] = B[k] + D[k]; }
  const med = a => { const s = Float32Array.from(a).sort(); return Math.abs(s[s.length >> 1]) || 1e-9; };
  const fa = 0.25 * med(ac), fb = 0.25 * med(bd);
  for (let k = 0; k < n * n; k++) { sx[k] = (A[k] - C[k]) / Math.max(ac[k], fa); sy[k] = (B[k] - D[k]) / Math.max(bd[k], fb); }
  return { sx, sy };
}
// Noisy quadrants: divide the differences by a smoothed sum of all four images, so detector noise
// enters the slopes linearly (white, no heavy tails from a near-zero denominator).
function bsdRatiosLinear(A, B, C, D, n, r = 2) {
  const s = new Float32Array(n * n); for (let k = 0; k < n * n; k++) s[k] = (A[k] + B[k] + C[k] + D[k]) / 2;
  const S = blur(s, r, n), fl = 0.25 * Math.abs(stats(S).mean || 1e-9), sx = new Float32Array(n * n), sy = new Float32Array(n * n);
  for (let k = 0; k < n * n; k++) { const d = Math.max(S[k], fl); sx[k] = (A[k] - C[k]) / d; sy[k] = (B[k] - D[k]) / d; }
  return { sx, sy };
}
// Line streaks that differ between detectors (amplifier offsets) put a bias on every line of the y slope; integrated, it
// becomes horizontal bands in the BSD height (a random walk down the image). lineBias compares the line-to-line spread of
// each line's median y slope with the same spread taken column to column (which shares the noise and the sample's texture
// but not line streaks), like the AFM line check (LINE_RATIO). Above `gate` it removes the streak part of the line profile:
// with `wiener` (default) frequency by frequency, keeping the share of the profile's power that the x slope's column
// profile (the same kind of quantity, no line streaks) says the sample itself has; otherwise the part a running mean over
// `win` lines does not keep. Where streaks and sample have the same slow frequencies they cannot be told apart and some
// streak stays. x-slope biases need no fix: a constant per line does not reach the integrated height.
export const SLOPE_LINES = { on: true, detectWin: 5, win: 63, gate: 3, wiener: true, band: 4 };
export function lineBias(sy, n = N, opts = SLOPE_LINES, sx = null) {
  if (!opts.on) return { sy, used: false };
  const rm = new Float32Array(n), row = new Float32Array(n);
  for (let y = 0; y < n; y++) { for (let x = 0; x < n; x++) row[x] = sy[y * n + x]; rm[y] = Float32Array.from(row).sort()[n >> 1]; }
  const excess = (m, win) => { const half = win >> 1, ex = new Float32Array(n);
    for (let y = 0; y < n; y++) { let s = 0, c = 0; for (let k = Math.max(0, y - half); k <= Math.min(n - 1, y + half); k++) { s += m[k]; c++; } ex[y] = m[y] - s / c; }
    return ex; };
  const ed = excess(rm, opts.detectWin); let sd = 0; for (const v of ed) sd += v * v; sd = Math.sqrt(sd / n);
  // control: the same statistic across the image (median of each column, column to column), which shares the noise and
  // the sample's texture but not the line streaks
  const cm = new Float32Array(n), col = new Float32Array(n);
  for (let x = 0; x < n; x++) { for (let y = 0; y < n; y++) col[y] = sy[y * n + x]; cm[x] = Float32Array.from(col).sort()[n >> 1]; }
  const ec = excess(cm, opts.detectWin); let sc = 0; for (const v of ec) sc += v * v; sc = Math.sqrt(sc / n);
  const ratio = sd / (sc || 1e-30), used = ratio > opts.gate;
  if (!used) return { sy, used, ratio };
  let ex;
  if (opts.wiener && sx) { // per frequency: line profile = sample profile + streaks; the sample's share is estimated from the
    // column profile of the x slope (same kind of quantity, no line streaks), and only the excess is removed
    const cx = new Float32Array(n); for (let x = 0; x < n; x++) { for (let y = 0; y < n; y++) col[y] = sx[y * n + x]; cx[x] = Float32Array.from(col).sort()[n >> 1]; }
    const L = 2 * n, spec = m => { const mu = m.reduce((a, b) => a + b, 0) / n, re = new Float64Array(L), im = new Float64Array(L);
      for (let i = 0; i < n; i++) { re[i] = m[i] - mu; re[L - 1 - i] = m[i] - mu; } fft1(re, im, false); return { re, im, mu }; };
    const R = spec(rm), X = spec(cx), pw = (F, k) => F.re[k] ** 2 + F.im[k] ** 2, sm = (F, k) => { let s = 0, c = 0; for (let d = -opts.band; d <= opts.band; d++) { const j = (k + d + L) % L; s += pw(F, j); c++; } return s / c; };
    const re = new Float64Array(L), im = new Float64Array(L);
    for (let k = 0; k < L; k++) { const sr = sm(R, k), sp = sm(X, k), g = sr > 0 ? Math.max(0, sr - sp) / sr : 0; re[k] = g * R.re[k]; im[k] = g * R.im[k]; }
    fft1(re, im, true); ex = new Float32Array(n); for (let i = 0; i < n; i++) ex[i] = re[i];
  } else ex = excess(rm, opts.win);
  const o = new Float32Array(n * n); for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[y * n + x] = sy[y * n + x] - ex[y];
  return { sy: o, used, ratio };
}
// Line streaks from the SE image (section 39). The up-down streak (B-D amplifier offsets) adds a constant to each line's
// y slope, and from the BSD images alone that cannot be told from the sample's own mean slope down the image (section 35).
// The SE image, taken in the same scan, brightens with the slope's size (tilt contrast) whatever its sign: per line, a
// wrong offset d moves |(sx, sy - d)| away from where the SE image is bright. Fit SE ~ a_line + b |slope| (b shared, a per line,
// which also absorbs the SE image's own line offsets), then pick each line's d by least squares; 3 passes. Used only when
// lineBias found streaks, the fit holds (r >= minR, b > 0), and the d found on the left half of the columns predicts the
// right half's (conf >= minConf); the correction is scaled by conf. As tuned: streaks must be strong (line-to-line spread at least
// minRatio times the column-to-column one, as for the raw-image fix): weaker ones (1 % offsets, ratio 3.4-4.2) gain little, and
// the two inputs without streaks that passed lineBias's gate (a 3-detector JPEG, bright clipping) scored 3.1-3.7 and lost from it.
// conf is kept as a diagnostic only (scale false, minConf -1): the halves disagree from the sample's own structure even
// where the whole-line fix is right.
export const SE_LINES = { on: true, iters: 3, minR: 0.4, minConf: -1, blur: 1, scale: false, confWin: 0, minRatio: 5 };
export function seLineFix(sx, sy, se, n = N, opts = SE_LINES) {
  if (!opts.on || !se) return { sy, used: false };
  const X = blur(sx, opts.blur, n), Y = blur(sy, opts.blur, n), S = blur(se, opts.blur, n);
  let sd = 0; for (let i = 0; i < n * n; i++) sd += Y[i] * Y[i]; sd = Math.sqrt(sd / (n * n));
  const R = 3 * sd, m = new Float64Array(n);
  const fitB = d => { let num = 0, den = 0, ss = 0; for (let y = 0; y < n; y++) { let ms = 0, mm = 0;
      for (let x = 0; x < n; x++) { const i = y * n + x; m[x] = Math.hypot(X[i], Y[i] - d[y]); ms += S[i]; mm += m[x]; } ms /= n; mm /= n;
      for (let x = 0; x < n; x++) { const a = S[y * n + x] - ms, c = m[x] - mm; num += a * c; den += c * c; ss += a * a; } }
    return { b: num / (den || 1e-30), r: num / Math.sqrt((den * ss) || 1e-30) }; };
  const err = (y, d, b, x0, x1) => { let ms = 0, mm = 0; for (let x = x0; x < x1; x++) { const i = y * n + x; m[x] = Math.hypot(X[i], Y[i] - d); ms += S[i]; mm += m[x]; }
    const c = x1 - x0; ms /= c; mm /= c; let e = 0; for (let x = x0; x < x1; x++) { const r = (S[y * n + x] - ms) - b * (m[x] - mm); e += r * r; } return e; };
  const lineD = (y, b, x0, x1) => { let bd = 0, be = Infinity; for (let step = R / 15, lo = -R, hi = R; step > R / 2000; step /= 6) {
      for (let d = lo; d <= hi + 1e-12; d += step) { const e = err(y, d, b, x0, x1); if (e < be) { be = e; bd = d; } } lo = bd - step; hi = bd + step; }
    return bd; };
  let d = new Float64Array(n), fit = fitB(d); const r0 = fit.r;
  for (let it = 0; it < opts.iters && fit.b > 0; it++) { const nd = new Float64Array(n); for (let y = 0; y < n; y++) nd[y] = lineD(y, fit.b, 0, n); d = nd; fit = fitB(d); }
  if (!(fit.b > 0) || fit.r < opts.minR) return { sy, used: false, r: fit.r, b: fit.b };
  const h = n >> 1, dl = new Float64Array(n), dr = new Float64Array(n);
  for (let y = 0; y < n; y++) { dl[y] = lineD(y, fit.b, 0, h); dr[y] = lineD(y, fit.b, h, n); }
  const sm = a => { if (!opts.confWin) return a; const hw = opts.confWin >> 1, o = new Float64Array(n);
    for (let y = 0; y < n; y++) { let s = 0, c = 0; for (let k = Math.max(0, y - hw); k <= Math.min(n - 1, y + hw); k++) { s += a[k]; c++; } o[y] = s / c; } return o; };
  const L = sm(dl), Rr = sm(dr);
  let ml = 0, mr = 0; for (let y = 0; y < n; y++) { ml += L[y]; mr += Rr[y]; } ml /= n; mr /= n;
  let sa = 0, sb = 0, sc = 0; for (let y = 0; y < n; y++) { const a = L[y] - ml, c = Rr[y] - mr; sa += a * c; sb += a * a; sc += c * c; }
  const conf = sa / Math.sqrt((sb * sc) || 1e-30);
  if (!(conf >= opts.minConf)) return { sy, used: false, r: fit.r, b: fit.b, conf };
  const w = opts.w ?? (opts.scale === 'sb' ? 2 * conf / (1 + conf) : opts.scale ? conf : 1), o = new Float32Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[y * n + x] = sy[y * n + x] - w * d[y];
  return { sy: o, used: true, r0, r: fit.r, b: fit.b, conf, d, w };
}
// Detector line offsets, corrected on the raw images (before any ratio, where an offset would be divided by the local
// brightness and spread into both slopes). Each detector minus the mean of all detectors cancels the sample's brightness
// and leaves its slope signal plus its own line offsets. Per detector, the line-to-line spread of that difference's line
// medians is compared with the column-to-column spread (as in lineBias); if any detector is above `gate`, every detector's
// line profile is replaced by its running mean over `win` lines (the slow part may be the sample's own profile and stays).
// On since section 32, with the pair scheme below (the high-pass form lowered BSD height r with the Wiener lineBias, section 22).
// gate 5: faint streaks (ratio 3.6-4.2 at 1% offsets) are within the line-median error, and fixing them cost ~0.003 r; 2% and up score 6.3+.
export const DET_LINES = { on: true, detectWin: 5, win: 63, gate: 5, pairs: true, free: true };
export function detectorLineOffsets(imgs, n = N, opts = DET_LINES, dy = null) {
  if (!dy && opts.pairs && imgs.length === 4) dy = [0, 1, 0, -1]; // labelled quadrants: A, C left-right, B, D up-down
  if (!opts.on || imgs.length < 2 || (opts.pairs && !dy)) return { imgs, used: false }; // pairs: only the labelled 4-quadrant layout (A-C left-right, B-D up-down)
  const K = imgs.length, M = new Float32Array(n * n);
  for (const a of imgs) for (let i = 0; i < n * n; i++) M[i] += a[i] / K;
  const med = arr => Float32Array.from(arr).sort()[arr.length >> 1];
  const hp = (m, win) => { const half = win >> 1, o = new Float32Array(n);
    for (let y = 0; y < n; y++) { let s = 0, c = 0; for (let k = Math.max(0, y - half); k <= Math.min(n - 1, y + half); k++) { s += m[k]; c++; } o[y] = m[y] - s / c; } return o; };
  const rms = a => Math.sqrt(a.reduce((s, v) => s + v * v, 0) / a.length);
  const rows = [], ratios = [], line = new Float32Array(n);
  for (const a of imgs) {
    const rm = new Float32Array(n), cm = new Float32Array(n);
    for (let y = 0; y < n; y++) { for (let x = 0; x < n; x++) line[x] = a[y * n + x] - M[y * n + x]; rm[y] = med(line); }
    for (let x = 0; x < n; x++) { for (let y = 0; y < n; y++) line[y] = a[y * n + x] - M[y * n + x]; cm[x] = med(line); }
    rows.push(rm); ratios.push(rms(hp(rm, opts.detectWin)) / (rms(hp(cm, opts.detectWin)) || 1e-30));
  }
  const used = Math.max(...ratios) > opts.gate;
  if (!used) return { imgs, used, ratios };
  if (opts.pairs && dy) { // each line's median of (detector - mean) is the streak plus that detector's share of the sample's
    // own slope down the image (a line's mean left-right slope is ~0). That share is d_y(k) times one profile common to all
    // detectors, so per line the profile is fitted across detectors on the (centred) d_y and everything else removed.
    // Labelled quadrants (d_y 0, 1, 0, -1): A and C lose their whole line median, B and D only the part they share; the
    // B-D difference (the sample's y slope) is left to lineBias. Free detectors: d_y from bsdSeparateN's first pass.
    const dm = dy.reduce((a, b) => a + b, 0) / K, d = dy.map(v => v - dm), dd = d.reduce((a, b) => a + b * b, 0) || 1e-30;
    const prof = rows.map(() => new Float32Array(n));
    const mY = new Float32Array(n);
    for (let y = 0; y < n; y++) { let m = 0; for (let k = 0; k < K; k++) m += d[k] * rows[k][y]; m /= dd; mY[y] = m; for (let k = 0; k < K; k++) prof[k][y] = rows[k][y] - d[k] * m; }
    if (opts.dyWin) { const f = hp(mY, opts.dyWin); for (let y = 0; y < n; y++) for (let k = 0; k < K; k++) prof[k][y] += d[k] * f[y]; }
    const out = imgs.map((a, k) => { const o = new Float32Array(n * n); for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[y * n + x] = a[y * n + x] - prof[k][y]; return o; });
    return { imgs: out, used, ratios };
  }
  const out = imgs.map((a, k) => { const ex = hp(rows[k], opts.win), o = new Float32Array(n * n);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[y * n + x] = a[y * n + x] - ex[y]; return o; });
  return { imgs: out, used, ratios };
}
// aspect = grid pixel height / width (pixel_y_um / pixel_x_um). A non-square image stretched onto the
// square grid has non-square grid pixels; the BSD contrast measures the physical slope, so the grid
// slope in y is the physical slope times aspect (times the x pixel, common to both).
export function bsdSeparate(A, B, C, D, n = N, slopeSmooth = SLOPE_SMOOTH, aspect = 1, se = null) {
  const raw4 = [A, B, C, D];
  const dl = detectorLineOffsets([A, B, C, D], n); [A, B, C, D] = dl.imgs;
  const comp = new Float32Array(n * n);
  for (let k = 0; k < n * n; k++) comp[k] = (A[k] + B[k] + C[k] + D[k]) / 4;
  let { sx, sy } = bsdRatios(A, B, C, D, n), preBlur = 0;
  const nz = noiseSigma(sx, n), sd = stats(sx).std, snr = nz ? (sd * sd - nz * nz) / (nz * nz) : Infinity;
  if (snr < NOISY_SNR) {
    preBlur = snr < 0.1 ? 2 : 1;
    ({ sx, sy } = bsdRatios(blur(A, preBlur, n), blur(B, preBlur, n), blur(C, preBlur, n), blur(D, preBlur, n), n));
  }
  // remove a global tilt (detector imbalance) before integration
  const mx = stats(sx).mean, my = stats(sy).mean;
  for (let k = 0; k < n * n; k++) { sx[k] -= mx; sy[k] = (sy[k] - my) * aspect; }
  const lb = lineBias(sy, n, SLOPE_LINES, sx); sy = lb.sy;
  const strong = Math.max(lb.ratio || 0, ...(dl.ratios || [0])) >= SE_LINES.minRatio;
  const sl = (lb.used || dl.used) && strong && se ? seLineFix(sx, sy, se, n) : { used: false }; if (sl.used) sy = sl.sy;
  if (sl.used) sl.why = [+(lb.ratio || 0).toFixed(2), +Math.max(0, ...(dl.ratios || [0])).toFixed(2)];
  const fx = slopeSmooth ? blur(sx, slopeSmooth, n) : sx, fy = slopeSmooth ? blur(sy, slopeSmooth, n) : sy;
  let wiener = null, hRaw, heightReg = null;
  if (snr < NOISY_SNR && HEIGHT_WIENER.on) {
    const r0 = bsdRatiosLinear(A, B, C, D, n, HEIGHT_WIENER.den), m0x = stats(r0.sx).mean, m0y = stats(r0.sy).mean;
    for (let k = 0; k < n * n; k++) { r0.sx[k] -= m0x; r0.sy[k] = (r0.sy[k] - m0y) * aspect; }
    if (lb.used) r0.sy = lineBias(r0.sy, n, { ...SLOPE_LINES, gate: 0 }, r0.sx).sy;
    if (sl.used) r0.sy = seLineFix(r0.sx, r0.sy, se, n, { ...SE_LINES, minR: -1, minConf: -1, w: sl.w }).sy;
    wiener = frankotWiener(r0.sx, r0.sy, noiseSigma(r0.sx, n), noiseSigma(r0.sy, n), n);
    hRaw = wiener.height;
    heightReg = levelHeight(frankotChellappa(fx, fy, n), n).height;
  } else hRaw = frankotChellappa(fx, fy, n);
  const lv = levelHeight(hRaw, n), height = lv.height;
  // SE is registered to the slope of the unsmoothed height: smoothing moved its sharpest edges
  // (512 px brass set: SE 0.003 -> 0.33 µm off with the smoothed height).
  const heightSharp = wiener ? height : slopeSmooth ? levelHeight(frankotChellappa(sx, sy, n), n, lv.bowl).height : height;
  return { comp, sx, sy, height, heightSharp, bowl: lv.bowl, bowlShare: lv.share, preBlur, slopeSnr: snr, wiener: wiener ? wiener.kept : null, heightReg: heightReg || height, lineBias: lb.used || dl.used, detLines: dl.used, seLines: sl.used ? [+sl.r0.toFixed(3), +sl.r.toFixed(3), +sl.conf.toFixed(3), ...sl.why] : null,
    heightNoSE: sl.used ? bsdSeparate(...raw4, n, slopeSmooth, aspect, null).height : null }; // for the AFM line fix (afmRowFixSE)
}
// Curl energy of a slope field relative to its energy: 0 for a field that is the gradient of a
// surface. Used to tell the detector layout from the data.
export function curlRatio(gx, gy, n = N) {
  const a = gradient(gy, n).gx, b = gradient(gx, n).gy;
  let c = 0, e = 0;
  for (let y = 2; y < n - 2; y++) for (let x = 2; x < n - 2; x++) { const i = y * n + x; c += (a[i] - b[i]) ** 2; e += gx[i] ** 2 + gy[i] ** 2; }
  return c / (e || 1e-30);
}
// Least-squares quadratic surface removal ("remove curvature").
export function quadLevel(a, n = N, mask = null) {
  const bx = i => (i % n) / n - 0.5, by = i => Math.floor(i / n) / n - 0.5;
  const basis = [() => 1, bx, by, i => bx(i) ** 2, i => bx(i) * by(i), i => by(i) ** 2];
  const c = lsq(basis, a, mask ? (i => mask[i]) : (() => true), n), o = new Float32Array(n * n);
  for (let i = 0; i < n * n; i++) { let v = 0; for (let j = 0; j < 6; j++) v += c[j] * basis[j](i); o[i] = a[i] - v; }
  return o;
}
// Plane-level a BSD height; also remove the quadratic "bowl" when it carries most of the relief
// (share >= BOWL_SHARE). BSD integration has no reliable long wavelengths: on the published
// sem2surface images the integrated height was 53 % (Vickers) and 96 % (P33) one bowl, against
// 20-40 % for the phantoms' true surfaces. Removing it always cost the phantoms' BSD height r
// 0.998 -> 0.86-0.92, so it is removed only when it dominates. Pass force = true/false to override.
export const BOWL_SHARE = 0.8;
export function levelHeight(h, n = N, force = null) {
  const p = planeLevel(h, n), q = quadLevel(p, n), vp = stats(p).std ** 2, vq = stats(q).std ** 2, share = vp ? 1 - vq / vp : 0;
  const bowl = force ?? share >= BOWL_SHARE;
  return { height: bowl ? q : p, bowl, share };
}
// Symmetric eigen-decomposition (Jacobi), for the small detector covariance matrix.
function eigSym(M) {
  const m = M.length, a = M.map(r => [...r]), V = a.map((_, i) => a.map((_, j) => +(i === j)));
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0; for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) off += a[i][j] ** 2;
    if (off < 1e-24) break;
    for (let p = 0; p < m; p++) for (let q = p + 1; q < m; q++) {
      if (Math.abs(a[p][q]) < 1e-300) continue;
      const th = 0.5 * Math.atan2(2 * a[p][q], a[q][q] - a[p][p]), c = Math.cos(th), s = Math.sin(th);
      for (let k = 0; k < m; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
      for (let k = 0; k < m; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
      for (let k = 0; k < m; k++) { const x = V[k][p], y = V[k][q]; V[k][p] = c * x - s * y; V[k][q] = s * x + c * y; }
    }
  }
  return a.map((_, i) => ({ value: a[i][i], vector: V.map(r => r[i]) })).sort((x, y) => y.value - x.value);
}
// Height from 3 or more BSD detectors at unknown positions (e.g. a 3-segment detector, or
// quadrants whose labels are unknown or wrong). Same idea as the published multi-detector method
// (Neggers et al., Ultramicroscopy 2021; sem2surface): the log-ratio of each detector to the mean
// varies with the surface slope, so its two principal components span the slope field up to an
// unknown rotation. The rotation is the one that makes the field integrable (least curl, closed
// form); a general 2 x 2 mix was also tried and fitted the curl better but the real Vickers pyramid
// worse (r 0.990 -> 0.968), so it was not used. Up vs down (the sign) cannot be told without
// knowing where the detectors are: signAmbiguous is set, and a fit to AFM absorbs the sign.
// aspect = grid pixel height / width (section 10). The detectors see physical slopes; on a stretched grid the
// curl-free condition becomes d(sx)/dY = aspect * d(sy)/dX (grid pixels), and the y slope Frankot-Chellappa needs is
// aspect * sy. With aspect = 1 nothing changes.
export function bsdSeparateN(imgs, n = N, slopeSmooth = SLOPE_SMOOTH, aspect = 1, pass2 = false, se = null) {
  const dl = { used: false }; // detector order unknown: the line-offset fix needs each detector's position, found below, then a second pass
  const K = imgs.length, comp = new Float32Array(n * n), Lm = new Float64Array(n * n);
  const mean = imgs.map(a => Math.abs(stats(a).mean) || 1), L = imgs.map((a, k) => {
    const o = new Float32Array(n * n), fl = 1e-3 * mean[k];
    for (let i = 0; i < n * n; i++) { o[i] = Math.log(Math.max(fl, a[i]) / mean[k]); Lm[i] += o[i] / K; comp[i] += a[i] / K; }
    return o;
  });
  for (const o of L) { let s = 0; for (let i = 0; i < n * n; i++) { o[i] -= Lm[i]; s += o[i]; } s /= n * n; for (let i = 0; i < n * n; i++) o[i] -= s; }
  const Cv = L.map(a => L.map(b => { let s = 0; for (let i = 0; i < n * n; i++) s += a[i] * b[i]; return s / (n * n); }));
  const ev = eigSym(Cv), pc = [0, 1].map(j => { const o = new Float32Array(n * n), v = ev[j].vector; for (let k = 0; k < K; k++) for (let i = 0; i < n * n; i++) o[i] += v[k] * L[k][i]; return o; });
  const solve = (p1, p2) => { // rotation (cos t, sin t) minimising the curl of (c p1 - s p2, s p1 + c p2)
    const g1 = gradient(p1, n), g2 = gradient(p2, n);
    let uu = 0, uv = 0, vv = 0, e = 0;
    for (let y = 2; y < n - 2; y++) for (let x = 2; x < n - 2; x++) { const i = y * n + x, U = aspect * g2.gx[i] - g1.gy[i], V = aspect * g1.gx[i] + g2.gy[i]; uu += U * U; uv += U * V; vv += V * V; e += p1[i] ** 2 + p2[i] ** 2; }
    const tr = uu + vv, lam = tr / 2 - Math.sqrt((uu - vv) ** 2 / 4 + uv * uv);
    let c = uv, s = lam - uu; if (Math.hypot(c, s) < 1e-30) { c = lam - vv; s = uv; } if (Math.hypot(c, s) < 1e-30) { c = 1; s = 0; }
    const h = Math.hypot(c, s); return { c: c / h, s: s / h, curl: lam / (e || 1e-30) };
  };
  const slopes = (p1, p2, r) => { const gx = new Float32Array(n * n), gy = new Float32Array(n * n); for (let i = 0; i < n * n; i++) { gx[i] = r.c * p1[i] - r.s * p2[i]; gy[i] = r.s * p1[i] + r.c * p2[i]; } return { gx, gy }; };
  const neg = pc[1].map(v => -v);
  const sm = a => slopeSmooth ? blur(a, slopeSmooth, n) : a;
  const p1 = sm(pc[0]), opts = [[p1, sm(pc[1])], [p1, sm(neg)]].map(([a, b]) => ({ a, b, r: solve(a, b) })), best = opts[0].r.curl <= opts[1].r.curl ? opts[0] : opts[1];
  let { gx, gy } = slopes(best.a, best.b, best.r);
  const raw = slopes(pc[0], best.b === opts[0].b ? pc[1] : neg, best.r);
  const lb = lineBias(gy, n, SLOPE_LINES, gx); gy = lb.sy; if (lb.used) raw.gy = lineBias(raw.gy, n, { ...SLOPE_LINES, gate: 0 }, raw.gx).sy;
  const sl = (pass2 || (lb.used && lb.ratio >= SE_LINES.minRatio)) && se ? seLineFix(gx, gy, se, n) : { used: false }; // SE line fix (section 39); pass2 = detector streaks found
  if (sl.used) { gy = sl.sy; raw.gy = seLineFix(raw.gx, raw.gy, se, n, { ...SE_LINES, minR: -1, minConf: -1 }).sy; sl.why = [+(lb.ratio || 0).toFixed(2), pass2 ? 1 : 0]; }
  const ya = a => aspect === 1 ? a : a.map(v => v * aspect);
  const lv = levelHeight(frankotChellappa(gx, ya(gy), n), n), height = lv.height;
  const heightSharp = slopeSmooth ? levelHeight(frankotChellappa(raw.gx, ya(raw.gy), n), n, lv.bowl).height : height;
  const share = (ev[0].value + ev[1].value) / (ev.reduce((s, e) => s + Math.max(0, e.value), 0) || 1);
  // each detector's position: regress its log-ratio residual on the recovered slopes (L_k ~ d_k . grad h).
  // A surface tilted towards a detector looks bright to it, i.e. brightness grows where the height
  // falls towards the detector: the detector sits at -d_k. Angles in degrees, x right, y down.
  const azimuths = L.map(o => { let xx = 0, xy = 0, yy = 0, bx = 0, by = 0;
    for (let i = 0; i < n * n; i++) { xx += gx[i] * gx[i]; xy += gx[i] * gy[i]; yy += gy[i] * gy[i]; bx += gx[i] * o[i]; by += gy[i] * o[i]; }
    const det = xx * yy - xy * xy || 1e-30; o.dy = (xx * by - xy * bx) / det; return Math.atan2(-(xx * by - xy * bx) / det, -(yy * bx - xy * by) / det) * 180 / Math.PI; });
  if (!pass2 && DET_LINES.free) { // per-detector line streaks, fixed on the raw images with the detectors' y positions just found (section 33)
    const fx = detectorLineOffsets(imgs, n, DET_LINES, L.map(o => o.dy));
    if (fx.used) { const s2 = bsdSeparateN(fx.imgs, n, slopeSmooth, aspect, true, se); return { ...s2, lineBias: true, detLines: true, seLines: s2.seLines ? [...s2.seLines.slice(0, 4), +Math.max(...fx.ratios).toFixed(2)] : null }; }
  }
  return { comp, sx: gx, sy: gy, height, heightSharp, bowl: lv.bowl, bowlShare: lv.share, curl: best.r.curl, curlOther: Math.max(opts[0].r.curl, opts[1].r.curl), slopeShare: share, signAmbiguous: true, detectors: K, azimuths, lineBias: lb.used || dl.used, seLines: sl.used ? [+sl.r0.toFixed(3), +sl.r.toFixed(3), +sl.conf.toFixed(3), ...sl.why] : null,
    heightNoSE: sl.used ? bsdSeparateN(imgs, n, slopeSmooth, aspect, pass2, null).height : null };
}
// Up vs down from detectors at unknown positions: turning every detector by 180 degrees and turning
// the surface upside down give identical images, so the images alone cannot decide it (the
// sem2surface code leaves it to a manual "flip height" switch). Three ways to fix it, strongest first:
// an AFM map (the fitted height scale must be positive), the known side of one detector, or a stated
// guess from the height distribution. flipSep turns the result upside down.
export function flipSep(sep) {
  const neg = a => a && a.map(v => -v);
  return { ...sep, sx: neg(sep.sx), sy: neg(sep.sy), height: neg(sep.height), heightSharp: neg(sep.heightSharp), heightReg: neg(sep.heightReg), heightNoSE: neg(sep.heightNoSE), azimuths: sep.azimuths?.map(a => a > 0 ? a - 180 : a + 180) };
}
// side: 'top' | 'right' | 'bottom' | 'left' (image coordinates, y down): flip when detector A's
// recovered direction points more than 90 degrees away from it.
export const SIDE_DEG = { right: 0, bottom: 90, left: 180, top: -90 };
export function orientByDetector(sep, side, k = 0) {
  if (!sep.azimuths || !(side in SIDE_DEG) || !(k >= 0 && k < sep.azimuths.length)) return { sep, flipped: false };
  const d = ((sep.azimuths[k] - SIDE_DEG[side]) % 360 + 540) % 360 - 180;
  return Math.abs(d) > 90 ? { sep: flipSep(sep), flipped: true } : { sep, flipped: false };
}
// Skewness of the height (interior). Indents, scratches, pores and grain-boundary grooves are pits,
// so most prepared surfaces have negative skewness (ISO 25178 Ssk); raised particles give positive.
// Used only as a labelled guess when |skew| >= SKEW_GUESS (a clearly one-sided surface).
export const SKEW_GUESS = 0.5;
export function heightSkew(h, n = N) {
  let s = 0, c = 0; for (let y = 8; y < n - 8; y++) for (let x = 8; x < n - 8; x++) { s += h[y * n + x]; c++; } const m = s / c;
  let m2 = 0, m3 = 0; for (let y = 8; y < n - 8; y++) for (let x = 8; x < n - 8; x++) { const d = h[y * n + x] - m; m2 += d * d; m3 += d * d * d; }
  m2 /= c; m3 /= c; return m3 / Math.pow(m2 || 1e-30, 1.5);
}
// Are the four quadrants labelled right? With the right labels (A opposite C, B opposite D) the
// slopes integrate; swapped labels leave a large curl. Compare with the best layout found from the
// data and switch only when the labelled one is clearly worse (LABEL_SWAP x the curl).
export const LABEL_SWAP = 3;
export function labelCheck(sep, imgs, n = N, slopeSmooth = SLOPE_SMOOTH, se = null) {
  const sm = a => slopeSmooth ? blur(a, slopeSmooth, n) : a;
  const curlLabelled = curlRatio(sm(sep.sx), sm(sep.sy), n), free = bsdSeparateN(imgs, n, slopeSmooth, 1, false, se);
  return { curlLabelled, curlFree: free.curl, swap: curlLabelled > LABEL_SWAP * free.curl, sep: free };
}
// Frankot-Chellappa with a mirror boundary. The mirror-extended 2n FFT it used to run is
// equivalent to a DCT (height) / DST (slopes) on the n grid: same result to 1e-9, ~3x faster.
// Central differences map cos(πu(x+½)/n) to -sin(πu/n)·sin(πu(x+½)/n), so each slope is
// expanded in sines and the height in cosines, and the least-squares height follows per frequency.
export function frankotChellappa(gx, gy, n = N) {
  const X = dctAxis(dctAxis(Float64Array.from(gx), 1, n), 0, n, false, true); // DCT in y, DST in x
  const Y = dctAxis(dctAxis(Float64Array.from(gy), 0, n), 1, n, false, true); // DCT in x, DST in y
  const Z = new Float64Array(n * n);
  for (let v = 0; v < n; v++) {
    const sv = Math.sin(Math.PI * v / n);
    for (let u = 0; u < n; u++) {
      if (!u && !v) continue;
      const su = Math.sin(Math.PI * u / n), k = v * n + u, d = su * su + sv * sv;
      if (d < 1e-12) continue;
      Z[k] = -((u ? su * X[k] : 0) + (v ? sv * Y[k] : 0)) / d;
    }
  }
  dctAxis(dctAxis(Z, 0, n, true), 1, n, true);
  const o = new Float32Array(n * n);
  let m = 0; for (let i = 0; i < n * n; i++) m += Z[i]; m /= n * n;
  for (let i = 0; i < n * n; i++) o[i] = Z[i] - m;
  return o;
}
// Wiener-filtered Frankot-Chellappa for noisy slopes. Per-pixel slope noise (sigma, from
// noiseSigma) integrates to height noise that grows as 1/frequency^2, so it swamps the broad relief
// rather than the fine detail; a fixed blur only removes the fine part. Here the slope spectrum is
// split into radial bands; in each band the noise power expected from white noise of the measured
// sigma is compared with the measured power, and the band is scaled by max(0, 1 - noise/power)
// (the Wiener gain) before integration.
// Used when the slope signal-to-noise is below NOISY_SNR; the differences are then divided by the
// 2 px-smoothed quadrant sum (bsdRatiosLinear). Stress dev seeds 500-502, quadrant noise 0.4 / 0.7 /
// 1.0: BSD height r 0.92 / 0.81 / 0.70 -> 0.93 / 0.84 / 0.76. The theoretical gain (alpha = 1) was
// best: alpha 0.5 / 1.5 / 2 gave r 0.53 / 0.75 / 0.35 at noise 1.0; 32, 64 or 128 bands the same.
// The Wiener height is smooth, so the AFM is still matched to the blurred-quadrant height
// (heightReg): matching it to the Wiener height cut AFM placement at noise 1.0 from 0.88 to 0.31.
export const HEIGHT_WIENER = { on: true, bins: 64, den: 2, alpha: 1 };
const _fcNoise = {};
function fcNoiseProfile(n, bins) {
  const key = n + ':' + bins; if (_fcNoise[key]) return _fcNoise[key];
  const r = rng(12345), g = () => { let u = 0; while (!u) u = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); };
  const a = new Float64Array(n * n), b = new Float64Array(n * n); for (let i = 0; i < n * n; i++) { a[i] = g(); b[i] = g(); }
  const X = dctAxis(dctAxis(a, 1, n), 0, n, false, true), Y = dctAxis(dctAxis(b, 0, n), 1, n, false, true);
  const px = new Float64Array(bins), py = new Float64Array(bins), c = new Float64Array(bins);
  for (let v = 0; v < n; v++) for (let u = 0; u < n; u++) { const k = _fcBin(u, v, n, bins); px[k] += X[v * n + u] ** 2; py[k] += Y[v * n + u] ** 2; c[k]++; }
  for (let k = 0; k < bins; k++) { px[k] /= c[k] || 1; py[k] /= c[k] || 1; }
  return (_fcNoise[key] = { px, py });
}
const _fcBin = (u, v, n, bins) => Math.min(bins - 1, Math.floor(Math.hypot(u, v) / (n * Math.SQRT2) * bins));
export function frankotWiener(gx, gy, sigX, sigY, n = N, bins = HEIGHT_WIENER.bins) {
  const X = dctAxis(dctAxis(Float64Array.from(gx), 1, n), 0, n, false, true);
  const Y = dctAxis(dctAxis(Float64Array.from(gy), 0, n), 1, n, false, true);
  const prof = fcNoiseProfile(n, bins), P = new Float64Array(bins), c = new Float64Array(bins);
  for (let v = 0; v < n; v++) for (let u = 0; u < n; u++) { const k = _fcBin(u, v, n, bins); P[k] += X[v * n + u] ** 2 + Y[v * n + u] ** 2; c[k]++; }
  const G = new Float64Array(bins); let kept = 0, tot = 0;
  for (let k = 0; k < bins; k++) { P[k] /= c[k] || 1; const Nk = HEIGHT_WIENER.alpha * (sigX * sigX * prof.px[k] + sigY * sigY * prof.py[k]); G[k] = P[k] > 0 ? Math.max(0, 1 - Nk / P[k]) : 0; kept += G[k] * c[k]; tot += c[k]; }
  for (let v = 0; v < n; v++) for (let u = 0; u < n; u++) { const i = v * n + u, w = G[_fcBin(u, v, n, bins)]; X[i] *= w; Y[i] *= w; }
  const Z = new Float64Array(n * n);
  for (let v = 0; v < n; v++) {
    const sv = Math.sin(Math.PI * v / n);
    for (let u = 0; u < n; u++) {
      if (!u && !v) continue;
      const su = Math.sin(Math.PI * u / n), k = v * n + u, d = su * su + sv * sv;
      if (d < 1e-12) continue;
      Z[k] = -((u ? su * X[k] : 0) + (v ? sv * Y[k] : 0)) / d;
    }
  }
  dctAxis(dctAxis(Z, 0, n, true), 1, n, true);
  const o = new Float32Array(n * n);
  let m = 0; for (let i = 0; i < n * n; i++) m += Z[i]; m /= n * n;
  for (let i = 0; i < n * n; i++) o[i] = Z[i] - m;
  return { height: o, gain: G, kept: kept / tot };
}
// DCT-II (and its inverse) along one axis via an n-point FFT (Makhoul 1980); dst=true gives
// DST-II with frequency u (1..n-1) stored at index u, via DST[u] = DCT[(-1)^x a][n-u].
const _dctTw = {};
function dctLine(get, set, n, inv) {
  const T = _dctTw[n] ??= (() => { const cw = new Float64Array(n), sw = new Float64Array(n);
    for (let k = 0; k < n; k++) { cw[k] = Math.cos(Math.PI * k / (2 * n)); sw[k] = Math.sin(Math.PI * k / (2 * n)); }
    return { cw, sw, re: new Float64Array(n), im: new Float64Array(n), t: new Float64Array(n) }; })();
  const { cw, sw, re, im } = T;
  if (!inv) {
    for (let k = 0; k < n / 2; k++) { re[k] = get(2 * k); re[n - 1 - k] = get(2 * k + 1); }
    im.fill(0); fft1(re, im, false);
    for (let k = 0; k < n; k++) set(k, re[k] * cw[k] + im[k] * sw[k]);
  } else {
    for (let k = 0; k < n; k++) { const X = get(k), Yv = k ? -get(n - k) : 0; re[k] = X * cw[k] - Yv * sw[k]; im[k] = X * sw[k] + Yv * cw[k]; }
    fft1(re, im, true);
    for (let k = 0; k < n / 2; k++) { set(2 * k, re[k]); set(2 * k + 1, re[n - 1 - k]); }
  }
  return T.t;
}
export function dctAxis(a, axis, n = N, inv = false, dst = false) {
  const t = new Float64Array(n), r = new Float64Array(n);
  for (let j = 0; j < n; j++) {
    const idx = axis === 0 ? (i => j * n + i) : (i => i * n + j);
    if (!dst) dctLine(i => a[idx(i)], (i, v) => { t[i] = v; }, n, inv);
    else {
      dctLine(i => (i & 1 ? -1 : 1) * a[idx(i)], (i, v) => { r[i] = v; }, n, false);
      t[0] = 0; for (let u = 1; u < n; u++) t[u] = r[n - u];
    }
    for (let i = 0; i < n; i++) a[idx(i)] = t[i];
  }
  return a;
}
export function planeLevel(a, n = N) {
  // least-squares plane removal (AFM tilt)
  let sx = 0, sy = 0, sz = 0, sxx = 0, syy = 0, sxy = 0, sxz = 0, syz = 0, c = n * n;
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    const z = a[y * n + x]; sx += x; sy += y; sz += z; sxx += x * x; syy += y * y; sxy += x * y; sxz += x * z; syz += y * z;
  }
  const M = [[sxx, sxy, sx], [sxy, syy, sy], [sx, sy, c]], v = [sxz, syz, sz];
  const p = solve3(M, v);
  const o = new Float32Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[y * n + x] = a[y * n + x] - (p[0] * x + p[1] * y + p[2]);
  return o;
}
function solve3(M, v) {
  const a = M.map((r, i) => [...r, v[i]]);
  for (let i = 0; i < 3; i++) {
    let p = i; for (let r = i + 1; r < 3; r++) if (Math.abs(a[r][i]) > Math.abs(a[p][i])) p = r;
    [a[i], a[p]] = [a[p], a[i]];
    for (let r = 0; r < 3; r++) if (r !== i) { const f = a[r][i] / a[i][i]; for (let k = i; k < 4; k++) a[r][k] -= f * a[i][k]; }
  }
  return [a[0][3] / a[0][0], a[1][3] / a[1][1], a[2][3] / a[2][2]];
}
function solveN(A, v) { // Gaussian elimination with partial pivoting (small dense systems)
  const m = v.length, a = A.map((r, i) => [...r, v[i]]);
  for (let i = 0; i < m; i++) {
    let p = i; for (let r = i + 1; r < m; r++) if (Math.abs(a[r][i]) > Math.abs(a[p][i])) p = r;
    [a[i], a[p]] = [a[p], a[i]];
    if (Math.abs(a[i][i]) < 1e-300) continue;
    for (let r = 0; r < m; r++) if (r !== i) { const f = a[r][i] / a[i][i]; for (let k = i; k <= m; k++) a[r][k] -= f * a[i][k]; }
  }
  return a.map((r, i) => (Math.abs(r[i]) < 1e-300 ? 0 : r[m] / r[i]));
}
// least squares afm ≈ Σ coef_j · basis_j over pixels where sel(i) is true
function lsq(basis, afm, sel, n) {
  const m = basis.length, AtA = Array.from({ length: m }, () => new Array(m).fill(0)), Atb = new Array(m).fill(0);
  const row = new Float64Array(m);
  for (let i = 0; i < n * n; i++) {
    if (!sel(i)) continue;
    for (let j = 0; j < m; j++) row[j] = basis[j](i);
    for (let j = 0; j < m; j++) { Atb[j] += row[j] * afm[i]; for (let k = j; k < m; k++) AtA[j][k] += row[j] * row[k]; }
  }
  for (let j = 0; j < m; j++) for (let k = 0; k < j; k++) AtA[j][k] = AtA[k][j];
  // tiny ridge keeps the system solvable when a basis is constant (e.g. no composition contrast)
  for (let j = 0; j < m; j++) AtA[j][j] += 1e-9 * (AtA[j][j] + 1);
  return solveN(AtA, Atb);
}
// ln C: what a Z-dependent quadrant asymmetry (λ·∇ln C) integrates to
export function leakBasis(comp, n = N) {
  const c = blur(comp, 1, n), s = stats(c), o = new Float32Array(n * n);
  const floor = Math.max(1e-6, 1e-3 * Math.abs(s.mean));
  for (let i = 0; i < n * n; i++) o[i] = Math.log(Math.max(floor, c[i]) / (Math.abs(s.mean) || 1));
  return o;
}
// Calibrate BSD height against AFM:  afm ≈ g·bsd [+ c·ln C] + plane.
// The plane (sample tilt, integration drift) is fitted jointly. The composition-leak term is
// kept only if it lowers the 2-fold cross-validated RMSE (left/right halves) by > 5 %, so the
// reported r and RMSE are honest. Pass comp = null to fit gain + plane only.
// Section 35: per-detector streaks that differ between the up-down detectors (B-D) put a bias on every line of the y
// slope. Per line this bias and the sample's own mean slope down the image enter the images the same way, so no image-only
// method can split them (lineBias keeps the share the x slope says the sample has). Integrated, the bias becomes a height
// error that is the same along each whole line. Where the AFM covers part of a line it measures that line's error, and the
// correction then holds across the whole field width. Used only when streaks were found (sep.lineBias). Per line: median over
// the AFM columns of (AFM - b)/a - BSD height, with a and b refitted on the corrected height (twice); lines the AFM does not
// cover take the nearest covered line's value (the height error there keeps drifting from it).
// With an AFM that covers most image lines, its line fix alone does better than the SE fix (section 39) followed by it
// (r 0.002-0.005 higher): run it on the height without the SE fix then. With a smaller AFM the SE-fixed height is kept,
// so lines the AFM does not reach keep the SE fix.
export function afmRowFixSE(height, heightNoSE, afm, mask, n = N, opts = AFM_ROWS, cover = 0.8) {
  if (heightNoSE) { const a = afmRowFix(heightNoSE, afm, mask, n, opts); if (a.used && a.rows >= cover * n) return { ...a, base: 'noSE' }; }
  return { ...afmRowFix(height, afm, mask, n, opts), base: 'SE' };
}
export const AFM_ROWS = { on: true, minCols: 24, minR: 0.5, iters: 3, cv: true };
export function afmRowFix(height, afm, mask, n = N, opts = AFM_ROWS) {
  if (!opts.on || !height || !afm || !mask) return { height, used: false };
  const idx = []; for (let i = 0; i < n * n; i++) if (mask[i] && Number.isFinite(afm[i]) && Number.isFinite(height[i])) idx.push(i);
  if (idx.length < opts.minCols * 8) return { height, used: false };
  const fit = h => { let sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0; const m = idx.length;
    for (const i of idx) { const x = h[i], y = afm[i]; sx += x; sy += y; sxx += x * x; sxy += x * y; syy += y * y; }
    const vx = sxx - sx * sx / m, vy = syy - sy * sy / m, cv = sxy - sx * sy / m, a = cv / (vx || 1e-30);
    return { a, b: (sy - a * sx) / m, r: cv / Math.sqrt((vx * vy) || 1e-30) }; };
  const f0 = fit(height); if (!(Math.abs(f0.r) >= opts.minR)) return { height, used: false, r0: f0.r };
  const med = v => v.length ? v.sort((p, q) => p - q)[v.length >> 1] : NaN;
  const fill = rows => { let first = -1, last = -1; for (let y = 0; y < n; y++) if (Number.isFinite(rows[y])) { if (first < 0) first = y; last = y; }
    if (first < 0) return null; const c = new Float32Array(n); let prev = rows[first];
    for (let y = 0; y < n; y++) { if (Number.isFinite(rows[y])) prev = rows[y]; c[y] = y < first ? rows[first] : y > last ? rows[last] : prev; } return c; };
  let f = f0, cur = height, beta = 1, rows = null; const out = new Float32Array(n * n);
  for (let it = 0; it < opts.iters; it++) {
    rows = new Float32Array(n).fill(NaN); const L = new Float32Array(n).fill(NaN), R = new Float32Array(n).fill(NaN);
    for (let y = 0; y < n; y++) { const v = [], xs = []; for (let x = 0; x < n; x++) { const i = y * n + x; if (mask[i] && Number.isFinite(afm[i])) { v.push((afm[i] - f.b) / f.a - height[i]); xs.push(x); } }
      if (v.length < opts.minCols) continue; const h = v.length >> 1; L[y] = med(v.slice(0, h)); R[y] = med(v.slice(h)); rows[y] = med(v); }
    if (opts.cv) { // the left half's line profile must predict the right half's (and back): a line streak does, an error that
      // is not the same along the line does not; the correction is scaled by that share (0-1).
      const lm = L.filter(Number.isFinite), rmn = R.filter(Number.isFinite); const ml = lm.reduce((a, b) => a + b, 0) / (lm.length || 1), mr = rmn.reduce((a, b) => a + b, 0) / (rmn.length || 1);
      let lr = 0, ll = 0, rr = 0; for (let y = 0; y < n; y++) if (Number.isFinite(L[y]) && Number.isFinite(R[y])) { const a = L[y] - ml, b = R[y] - mr; lr += a * b; ll += a * a; rr += b * b; }
      beta = Math.max(0, Math.min(1, lr / Math.sqrt((ll * rr) || 1e-30)));
    }
    const c = fill(rows); if (!c) return { height, used: false, r0: f0.r };
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) out[y * n + x] = height[y * n + x] + beta * c[y];
    cur = out; f = fit(cur);
  }
  let covered = 0; for (let y = 0; y < n; y++) if (Number.isFinite(rows[y])) covered++;
  return { height: Float32Array.from(cur), used: true, r0: f0.r, r: f.r, rows: covered, beta };
}
export function fitHeight(bsdH, afm, mask, n = N, comp = null) {
  const lb = comp ? leakBasis(comp, n) : null;
  const xs = i => (i % n) / n, ys = i => Math.floor(i / n) / n, one = () => 1, hb = i => bsdH[i];
  const models = { plain: [hb, xs, ys, one] };
  if (lb) models.leak = [hb, i => lb[i], xs, ys, one];
  const predict = (basis, coef, i) => { let v = 0; for (let j = 0; j < basis.length; j++) v += coef[j] * basis[j](i); return v; };
  // two-fold CV by left / right half; for a mask that sits mostly on one side (an AFM scan smaller than
  // the field) the split is at the mask's median column instead
  let cut = n / 2; { const cols = []; let nl = 0; for (let i = 0; i < n * n; i++) if (mask[i]) { cols.push(i % n); if (i % n < n / 2) nl++; }
    if (cols.length && (nl < 0.25 * cols.length || nl > 0.75 * cols.length)) { cols.sort((a, b) => a - b); cut = cols[cols.length >> 1]; } }
  const cvOf = basis => {
    const left = i => mask[i] && (i % n) < cut, right = i => mask[i] && (i % n) >= cut;
    const cl = lsq(basis, afm, left, n), cr = lsq(basis, afm, right, n);
    const pred = new Float32Array(n * n);
    let se = 0, k = 0;
    for (let i = 0; i < n * n; i++) { if (!mask[i]) continue; pred[i] = predict(basis, (i % n) < cut ? cr : cl, i); se += (pred[i] - afm[i]) ** 2; k++; }
    return { rmse: Math.sqrt(se / Math.max(k, 1)), r: pearson(pred, afm, mask) };
  };
  const cv = { plain: cvOf(models.plain) };
  if (lb) cv.leak = cvOf(models.leak);
  const useLeak = !!lb && cv.leak.rmse < 0.95 * cv.plain.rmse;
  const basis = useLeak ? models.leak : models.plain, coef = lsq(basis, afm, i => mask[i], n);
  const fit = new Float32Array(n * n);
  let se = 0, k = 0;
  for (let i = 0; i < n * n; i++) { fit[i] = predict(basis, coef, i); if (mask[i]) { se += (fit[i] - afm[i]) ** 2; k++; } }
  const relief = stats(Array.from(afm).filter((_, i) => mask[i]));
  const chosen = useLeak ? cv.leak : cv.plain;
  return { scale: coef[0], offset: coef[coef.length - 1], leak: useLeak ? coef[1] : 0, leakUsed: useLeak,
    fit, rmse: Math.sqrt(se / Math.max(k, 1)), r: pearson(fit, afm, mask), rCV: chosen.r, rmseCV: chosen.rmse,
    rPlainCV: cv.plain.r, rmsePlainCV: cv.plain.rmse, relief: relief.max - relief.min, reliefStd: relief.std };
}
// per-pixel class: 0 agree, 1 Z-biased (residual on a composition edge), 2 AFM needed, 255 no AFM
export function classify(fit, afm, comp, mask, n = N) {
  const res = new Float32Array(n * n), cls = new Uint8Array(n * n).fill(255);
  const vals = [];
  for (let i = 0; i < n * n; i++) if (mask[i]) { res[i] = fit[i] - afm[i]; vals.push(Math.abs(res[i])); }
  vals.sort((a, b) => a - b);
  const thr = 2.5 * (vals[Math.floor(vals.length / 2)] || 1e-9);
  const { gx, gy } = gradient(blur(comp, 1, n), n);
  const gm = new Float32Array(n * n); for (let i = 0; i < n * n; i++) gm[i] = Math.hypot(gx[i], gy[i]);
  const gs = stats(gm), edge = gs.mean + gs.std;
  const counts = [0, 0, 0];
  for (let i = 0; i < n * n; i++) {
    if (!mask[i]) continue;
    const c = Math.abs(res[i]) <= thr ? 0 : gm[i] > edge ? 1 : 2;
    cls[i] = c; counts[c]++;
  }
  const tot = counts[0] + counts[1] + counts[2];
  return { res, cls, thr, frac: counts.map(c => c / tot) };
}

/* ---------- planner ---------- */
export const ACTIONS = [
  { id: 'point_eds', name: 'Point EDS spectrum', minutes: 0.42, source: 'measured (brass, per-spectrum real time)' },
  { id: 'eds_map', name: 'EDS map 90×90', minutes: 67.5, source: 'measured (brass, cumulative real time)' },
  { id: 'afm', name: 'AFM frame', minutes: 16.7, source: 'measured (brass, lines ÷ line rate)' },
  { id: 'fire', name: 'FIRE mechanical map', minutes: 33.3, source: 'measured (polymer)' },
  { id: 'zoom_bsd', name: 'Zoomed BSD', minutes: 1, source: 'estimate (not recorded)' },
];
export function plan(layers, opts = {}) {
  const n = N, g = opts.grid || 4, lam = opts.lambda ?? 0.012, budget = opts.budget ?? 60;
  const costs = Object.fromEntries(ACTIONS.map(a => [a.id, (opts.costs && opts.costs[a.id]) ?? a.minutes]));
  const comp = layers.comp, h = layers.height;
  const cs = stats(comp), hg = gradient(h, n);
  const gm = new Float32Array(n * n); for (let i = 0; i < n * n; i++) gm[i] = Math.hypot(hg.gx[i], hg.gy[i]);
  const gms = stats(gm);
  const thrC = cs.mean;
  const s = n / g, rois = [];
  for (let ry = 0; ry < g; ry++) for (let rx = 0; rx < g; rx++) {
    const idx = [];
    for (let y = ry * s; y < (ry + 1) * s; y++) for (let x = rx * s; x < (rx + 1) * s; x++) idx.push(y * n + x);
    const cv = idx.map(i => comp[i]), gv = idx.map(i => gm[i]);
    const st = stats(cv), sg = stats(gv);
    const mix = cv.filter(v => v > thrC).length / cv.length, spread = 4 * mix * (1 - mix);
    let uComp = Math.min(1, st.std / (cs.std || 1) * 0.9);
    let uTopo = Math.min(1, sg.mean / ((gms.mean + gms.std) || 1));
    let amb;
    if (layers.cls) {
      const cl = idx.map(i => layers.cls[i]).filter(c => c !== 255);
      amb = cl.length ? cl.filter(c => c !== 0).length / cl.length : 0.5;
    } else {
      amb = Math.abs(pearson(cv, gv));
    }
    let uAmb = Math.min(1, amb * 1.5);
    const have = [];
    if (layers.edsConf != null) { uComp *= 1 - 0.5 * layers.edsConf; have.push('EDS'); }
    if (layers.afmConf != null) { uTopo *= 1 - 0.6 * layers.afmConf; have.push('AFM'); }
    const u = 0.4 * uComp + 0.35 * uTopo + 0.25 * uAmb;
    const gains = {
      point_eds: 0.6 * uComp * (1 - 0.6 * spread),
      eds_map: 0.9 * uComp * (0.4 + 0.6 * spread),
      afm: 0.85 * uTopo + 0.5 * uAmb,
      fire: 0.6 * uAmb + 0.2 * uComp,
      zoom_bsd: 0.25 * uTopo,
    };
    const scored = ACTIONS.map(a => ({ id: a.id, name: a.name, gain: gains[a.id], minutes: costs[a.id], score: gains[a.id] - lam * costs[a.id] }))
      .sort((a, b) => b.score - a.score);
    const best = scored[0];
    const driver = [['composition', uComp], ['topography', uTopo], ['BSD-vs-height ambiguity', uAmb]].sort((a, b) => b[1] - a[1])[0][0];
    rois.push({
      id: `R${ry * g + rx + 1}`, x0: rx * s, y0: ry * s, size: s,
      uncertainty: u, uComp, uTopo, uAmb, mix, have, driver,
      next: best, options: scored,
      why: `${(u * 100).toFixed(0)}% uncertainty, mostly ${driver}. ${best.name} buys ${best.gain.toFixed(2)} gain for ${best.minutes} min` +
        (scored[1] ? `; next best is ${scored[1].name} (${scored[1].score.toFixed(2)} vs ${best.score.toFixed(2)}).` : '.'),
    });
  }
  rois.sort((a, b) => b.uncertainty - a.uncertainty);
  rois.forEach((r, i) => r.rank = i + 1);
  // greedy schedule within the time budget
  const queue = rois.filter(r => r.next.score > 0).map(r => ({ roi: r.id, action: r.next.name, minutes: r.next.minutes, score: r.next.score, perMin: r.next.gain / r.next.minutes }))
    .sort((a, b) => b.score - a.score);
  let used = 0; const schedule = [];
  for (const q of queue) if (used + q.minutes <= budget) { used += q.minutes; schedule.push({ ...q, cumulative: +used.toFixed(2) }); }
  return { rois, schedule, used, budget, lambda: lam, costs };
}

/* ---------- synthetic brass phantom (known ground truth) ---------- */
export function phantom(seed = 7, opts = {}) {
  const n = N, r = rng(seed);
  const shift = opts.shift || [9.3, -5.6];
  const seeds = Array.from({ length: opts.grains || 34 }, () => ({ x: r() * n, y: r() * n, zn: r() < (opts.znFrac ?? 0.38) ? 1 : 0 }));
  const comp = new Float32Array(n * n), bound = new Float32Array(n * n);
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    let d1 = 1e9, d2 = 1e9, s1 = 0;
    for (const s of seeds) { const d = Math.hypot(x - s.x, y - s.y); if (d < d1) { d2 = d1; d1 = d; s1 = s.zn; } else if (d < d2) d2 = d; }
    comp[y * n + x] = s1; bound[y * n + x] = Math.exp(-((d2 - d1) ** 2) / 6);
  }
  const compS = blur(comp, 1, n);
  const h = new Float32Array(n * n);
  const bumps = Array.from({ length: 22 }, () => ({ x: r() * n, y: r() * n, s: 10 + r() * 28, a: (r() - 0.35) * 30 * (opts.relief ?? 1) }));
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) {
    let z = -6 * bound[y * n + x] + 3 * compS[y * n + x];
    for (const b of bumps) z += b.a * Math.exp(-((x - b.x) ** 2 + (y - b.y) ** 2) / (2 * b.s * b.s));
    h[y * n + x] = z;
  }
  const { gx, gy } = gradient(h, n), k = 0.09, zLeak = opts.zLeak || 0;
  const lc = new Float32Array(n * n); for (let i = 0; i < n * n; i++) lc[i] = Math.log(1 + 0.22 * compS[i]);
  const { gx: lx, gy: ly } = gradient(lc, n);
  const mk = () => new Float32Array(n * n);
  const A = mk(), B = mk(), C = mk(), D = mk(), SE = mk(), EDS = mk();
  for (let i = 0; i < n * n; i++) {
    const base = 1 + 0.22 * compS[i];
    const ex = k * gx[i] + zLeak * lx[i], ey = k * gy[i] + zLeak * ly[i];
    A[i] = base * (1 + ex) + 0.02 * gauss(r);
    B[i] = base * (1 + ey) + 0.02 * gauss(r);
    C[i] = base * (1 - ex) + 0.02 * gauss(r);
    D[i] = base * (1 - ey) + 0.02 * gauss(r);
    SE[i] = 0.4 + 0.9 * Math.hypot(gx[i], gy[i]) + 0.5 * bound[i] + 0.08 * compS[i] + 0.04 * gauss(r);
  }
  const edsTrue = mk();
  for (let i = 0; i < n * n; i++) { const lam = 40 * (1 - 0.32 * compS[i]); edsTrue[i] = lam + Math.sqrt(lam) * gauss(r); }
  const edsShift = opts.edsShift || [-3.2, 2.4];
  const EDSs = shiftImage(edsTrue, -edsShift[0], -edsShift[1], n);
  for (let i = 0; i < n * n; i++) EDS[i] = EDSs[i];
  const afmS = shiftImage(h, -shift[0], -shift[1], n);
  const AFM = mk();
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) AFM[y * n + x] = afmS[y * n + x] + 0.004 * x - 0.003 * y + 0.4 * gauss(r);
  return {
    channels: { SE, BSD_A: A, BSD_B: B, BSD_C: C, BSD_D: D, EDS_Cu: EDS, AFM_height: AFM },
    truth: { afmShift: shift, edsShift, height: h, comp: compS },
    fieldUm: 60,
  };
}

/* ---------- file formats ---------- */
export function parseNpy(buf) {
  const u8 = new Uint8Array(buf);
  if (u8[0] !== 0x93 || String.fromCharCode(...u8.slice(1, 6)) !== 'NUMPY') throw new Error('not a .npy file');
  const major = u8[6], hlen = major >= 2 ? new DataView(buf).getUint32(8, true) : new DataView(buf).getUint16(8, true);
  const hstart = major >= 2 ? 12 : 10;
  const header = new TextDecoder().decode(u8.slice(hstart, hstart + hlen));
  const descr = /'descr':\s*'([^']+)'/.exec(header)[1];
  if (/'fortran_order':\s*True/.test(header)) throw new Error('Fortran-ordered .npy is not supported');
  const shape = /'shape':\s*\(([^)]*)\)/.exec(header)[1].split(',').map(s => s.trim()).filter(Boolean).map(Number);
  const off = hstart + hlen, le = descr[0] !== '>';
  const t = descr.replace(/^[<>|=]/, '');
  const size = { f4: 4, f8: 8, u1: 1, i1: 1, u2: 2, i2: 2, u4: 4, i4: 4, b1: 1 }[t];
  if (!size) throw new Error('unsupported dtype ' + descr);
  if (shape.length < 2) throw new Error('need a 2-D array, got shape (' + shape.join(',') + ')');
  const h = shape[0], w = shape[1], step = shape.slice(2).reduce((a, b) => a * b, 1);
  const dv = new DataView(buf, off), out = new Float32Array(w * h);
  const rd = { f4: o => dv.getFloat32(o, le), f8: o => dv.getFloat64(o, le), u1: o => dv.getUint8(o), b1: o => dv.getUint8(o), i1: o => dv.getInt8(o), u2: o => dv.getUint16(o, le), i2: o => dv.getInt16(o, le), u4: o => dv.getUint32(o, le), i4: o => dv.getInt32(o, le) }[t];
  for (let i = 0; i < w * h; i++) out[i] = rd(i * step * size);
  return { data: out, w, h, note: step > 1 ? `3-D array: first slice of ${step} used` : '' };
}
export function encodeNpy(data, h, w) {
  let header = `{'descr': '<f4', 'fortran_order': False, 'shape': (${h}, ${w}), }`;
  const total = 10 + header.length + 1;
  header += ' '.repeat((64 - (total % 64)) % 64) + '\n';
  const out = new Uint8Array(10 + header.length + data.length * 4);
  out.set([0x93, 78, 85, 77, 80, 89, 1, 0]);
  new DataView(out.buffer).setUint16(8, header.length, true);
  out.set(new TextEncoder().encode(header), 10);
  new Uint8Array(out.buffer, 10 + header.length).set(new Uint8Array(new Float32Array(data).buffer));
  return out;
}
export function parseCsv(text) {
  const rows = text.trim().split(/\r?\n/).filter(l => l.trim() && !/^[#%]/.test(l.trim()))
    .map(l => l.split(/[,;\t ]+/).filter(Boolean).map(Number));
  const numeric = rows.filter(r => r.length && r.every(Number.isFinite));
  if (numeric.length < 8) throw new Error('CSV needs a numeric matrix (one image row per line)');
  const w = Math.min(...numeric.map(r => r.length)), h = numeric.length;
  const out = new Float32Array(w * h);
  numeric.forEach((r, y) => { for (let x = 0; x < w; x++) out[y * w + x] = r[x]; });
  return { data: out, w, h };
}
export function guessRole(name) {
  const s = name.toLowerCase();
  if (/grain[_\- ]?labels?/.test(s)) return 'ignore';
  if (/(zn|cu|phase|heavy|comp\w*)[_\- ]?mask/.test(s)) return 'TRUE_COMP';
  if (/truth|true[_\- ]|ground[_\- ]?truth/.test(s)) {
    if (/height|topo/.test(s)) return 'TRUE_HEIGHT';
    if (/comp|phase|zn|heavy/.test(s)) return 'TRUE_COMP';
  }
  if (/afm|height|topo/.test(s)) return 'AFM';
  if (/eds|edx|cu|zn|map|counts/.test(s)) return 'EDS';
  const q = /(?:bsd|bse)[_\- ]?(a|b|c|d|q?[1-4])(?![a-z0-9])|(?:quad(?:rant)?|detector|det|segment)[_\- ]?([a-d1-4])(?![a-z0-9])/.exec(s);
  if (q) { const k = (q[1] || q[2]).replace('q', ''); return 'BSD_' + ({ 1: 'A', 2: 'B', 3: 'C', 4: 'D' }[k] || k.toUpperCase()); }
  if (/bsd|bse|backscatter/.test(s)) return 'BSD';
  if (/se\b|_se|sem|secondary|inlens|etd/.test(s)) return 'SE';
  return 'other';
}

/* ---------- TIFF: 8/16/32/64-bit grey or RGB; strips or tiles; uncompressed, LZW,
   Deflate (async only) or PackBits; horizontal and floating-point predictors ---------- */
function tiffLayout(buf) {
  const dv = new DataView(buf);
  const le = dv.getUint16(0) === 0x4949;
  if (!le && dv.getUint16(0) !== 0x4D4D) throw new Error('not a TIFF file');
  if (dv.getUint16(2, le) === 43) throw new Error('BigTIFF is not supported here: save as ordinary TIFF, PNG or .npy');
  const ifd = dv.getUint32(4, le), cnt = dv.getUint16(ifd, le), tags = {};
  const sz = { 1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8, 11: 4, 12: 8, 16: 8 };
  for (let i = 0; i < cnt; i++) {
    const e = ifd + 2 + i * 12, tag = dv.getUint16(e, le), type = dv.getUint16(e + 2, le), n = dv.getUint32(e + 4, le);
    const bytes = (sz[type] || 1) * n, off = bytes <= 4 ? e + 8 : dv.getUint32(e + 8, le), vals = [];
    if (off + bytes > buf.byteLength) continue;  // damaged or private tag: skip it
    for (let k = 0; k < Math.min(n, 1 << 20); k++) {
      const o = off + k * (sz[type] || 1);
      vals.push(type === 3 ? dv.getUint16(o, le) : type === 4 ? dv.getUint32(o, le) : type === 11 ? dv.getFloat32(o, le) : dv.getUint8(o));
    }
    tags[tag] = vals;
  }
  if (!tags[256] || !tags[257]) throw new Error('TIFF without image size');
  const L = { dv, le, w: tags[256][0], h: tags[257][0], bps: (tags[258] || [8])[0], comp: (tags[259] || [1])[0],
    spp: (tags[277] || [1])[0], fmt: (tags[339] || [1])[0], pred: (tags[317] || [1])[0], planar: (tags[284] || [1])[0] };
  L.tiled = !!tags[322];
  if (L.tiled) { L.cw = tags[322][0]; L.ch = tags[323][0]; L.offs = tags[324] || tags[273]; L.counts = tags[325] || tags[279]; }
  else { L.cw = L.w; L.ch = Math.min((tags[278] || [L.h])[0], L.h); L.offs = tags[273]; L.counts = tags[279]; }
  if (!L.offs) throw new Error('TIFF without image data offsets');
  if (!L.counts) L.counts = L.offs.map(() => L.cw * L.ch * L.spp * L.bps / 8);
  if (![1, 5, 8, 32946, 32773].includes(L.comp)) {
    const names = { 7: 'JPEG', 6: 'old JPEG', 34712: 'JPEG 2000', 50000: 'Zstandard', 34925: 'LZMA', 2: 'CCITT', 3: 'CCITT', 4: 'CCITT' };
    throw new Error(`TIFF compression ${names[L.comp] || 'code ' + L.comp} is not supported here: save as uncompressed or LZW TIFF, PNG or .npy`);
  }
  return L;
}
function lzwDecode(src, expected) {
  const pre = new Int32Array(4096), suf = new Uint8Array(4096), len = new Int32Array(4096);
  for (let i = 0; i < 256; i++) { pre[i] = -1; suf[i] = i; len[i] = 1; }
  let out = new Uint8Array(Math.max(expected, 1024)), op = 0, bit = 0, width = 9, next = 258, prev = -1;
  const total = src.length * 8;
  const read = () => {
    if (bit + width > total) return 257;
    let v = 0;
    for (let k = 0; k < width; k++, bit++) v = (v << 1) | ((src[bit >> 3] >> (7 - (bit & 7))) & 1);
    return v;
  };
  const emit = c => {
    const n = len[c];
    if (op + n > out.length) { const o2 = new Uint8Array(Math.max(out.length * 2, op + n)); o2.set(out); out = o2; }
    for (let k = n - 1, x = c; k >= 0; k--, x = pre[x]) out[op + k] = suf[x];
    op += n;
  };
  const first = c => { while (pre[c] >= 0) c = pre[c]; return suf[c]; };
  for (;;) {
    const code = read();
    if (code === 257) break;
    if (code === 256) { width = 9; next = 258; prev = -1; continue; }
    if (prev < 0) { if (code > 255) throw new Error('damaged LZW data'); emit(code); prev = code; continue; }
    if (code < next) {
      emit(code);
      if (next < 4096) { pre[next] = prev; suf[next] = first(code); len[next] = len[prev] + 1; next++; }
    } else if (code === next) {
      if (next < 4096) { pre[next] = prev; suf[next] = first(prev); len[next] = len[prev] + 1; next++; }
      emit(code);
    } else throw new Error('damaged LZW data');
    prev = code;
    if (next + 1 >= (1 << width) && width < 12) width++;   // TIFF "early change"
  }
  return out.subarray(0, op);
}
function packBitsDecode(src, expected) {
  const out = new Uint8Array(expected); let i = 0, o = 0;
  while (i < src.length && o < expected) {
    const n = (src[i] << 24) >> 24; i++;
    if (n >= 0) { for (let k = 0; k <= n && o < expected; k++) out[o++] = src[i++]; }
    else if (n !== -128) { const v = src[i++]; for (let k = 0; k < 1 - n && o < expected; k++) out[o++] = v; }
  }
  return out;
}
async function inflate(src) {
  return new Uint8Array(await new Response(new Blob([src]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer());
}
function tiffDecode(L, raws) {
  const { w, h, bps, spp, fmt, le, pred, planar, cw, ch } = L, bpb = bps / 8;
  const sppC = planar === 2 ? 1 : spp;   // planar: the first plane only
  const rdF = bps === 8 ? (d, o) => d.getUint8(o) : bps === 16 ? (fmt === 2 ? (d, o) => d.getInt16(o, le) : (d, o) => d.getUint16(o, le))
    : bps === 32 ? (fmt === 3 ? (d, o) => d.getFloat32(o, le) : fmt === 2 ? (d, o) => d.getInt32(o, le) : (d, o) => d.getUint32(o, le))
    : bps === 64 && fmt === 3 ? (d, o) => d.getFloat64(o, le) : null;
  if (!rdF) throw new Error(bps + '-bit TIFF is not supported');
  const out = new Float32Array(w * h), across = Math.ceil(w / cw), nc = Math.min(3, sppC);
  const perPlane = across * Math.ceil(h / ch);
  for (let c = 0; c < Math.min(raws.length, perPlane); c++) {
    let u8 = raws[c];
    const x0 = (c % across) * cw, y0 = Math.floor(c / across) * ch;
    const rows = L.tiled ? ch : Math.min(ch, h - y0), rowLen = cw * sppC;
    if (pred === 3 && fmt === 3) {   // floating-point predictor: byte-wise differencing, then byte planes (most significant first)
      const rb = rowLen * bpb, fixed = new Uint8Array(u8.length);
      for (let r = 0; r < rows; r++) {
        const s = r * rb;
        for (let k = 1; k < rb && s + k < u8.length; k++) u8[s + k] = (u8[s + k] + u8[s + k - 1]) & 255;
        for (let i = 0; i < rowLen; i++) for (let b = 0; b < bpb; b++) {
          const src = s + b * rowLen + i, dst = s + i * bpb + (le ? bpb - 1 - b : b);
          if (src < u8.length) fixed[dst] = u8[src];
        }
      }
      u8 = fixed;
    }
    const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
    const hor = pred === 2 && fmt !== 3;
    const prevS = new Float64Array(sppC);
    for (let r = 0; r < rows; r++) {
      const y = y0 + r;
      for (let i = 0; i < cw; i++) {
        let v = 0;
        for (let s = 0; s < sppC; s++) {
          const o = ((r * cw + i) * sppC + s) * bpb;
          if (o + bpb > u8.length) continue;
          let x = rdF(dv, o);
          if (hor) {   // horizontal differencing, wrapped to the sample width
            if (i > 0) { x = x + prevS[s]; if (fmt !== 3) { const m = 2 ** bps; x = ((x % m) + m) % m; if (fmt === 2 && x >= m / 2) x -= m; } }
            prevS[s] = x;
          }
          if (s < nc) v += x;
        }
        const xx = x0 + i;
        if (y < h && xx < w) out[y * w + xx] = v / nc;
      }
    }
  }
  const notes = [];
  if (spp > 1) notes.push(planar === 2 ? 'planar colour TIFF: first plane used' : 'colour TIFF averaged to grey');
  if (L.comp !== 1) notes.push({ 5: 'LZW', 8: 'Deflate', 32946: 'Deflate', 32773: 'PackBits' }[L.comp] + ' TIFF');
  return { data: out, w, h, note: notes.join('; ') };
}
function tiffChunks(L, buf) {
  const u8 = new Uint8Array(buf), expected = L.cw * L.ch * (L.planar === 2 ? 1 : L.spp) * L.bps / 8;
  return L.offs.map((o, k) => ({ raw: u8.slice(o, o + L.counts[k]), expected }));
}
export function parseTiff(buf) {
  const L = tiffLayout(buf);
  if (L.comp === 8 || L.comp === 32946) throw new Error('Deflate TIFF needs parseTiffAsync');
  const raws = tiffChunks(L, buf).map(({ raw, expected }) =>
    L.comp === 5 ? lzwDecode(raw, expected) : L.comp === 32773 ? packBitsDecode(raw, expected) : raw);
  return tiffDecode(L, raws);
}
export async function parseTiffAsync(buf) {
  const L = tiffLayout(buf);
  if (L.comp !== 8 && L.comp !== 32946) return parseTiff(buf);
  const raws = [];
  for (const { raw } of tiffChunks(L, buf)) raws.push(await inflate(raw));
  return tiffDecode(L, raws);
}
export function isTiff(u8) {
  return u8.length > 4 && ((u8[0] === 0x49 && u8[1] === 0x49 && u8[2] === 42 && u8[3] === 0) || (u8[0] === 0x4D && u8[1] === 0x4D && u8[2] === 0 && (u8[3] === 42 || u8[3] === 43)));
}

/* ---------- stored (uncompressed) ZIP ---------- */
const CRC = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
function crc32(u8) { let c = 0xFFFFFFFF; for (let i = 0; i < u8.length; i++) c = CRC[(c ^ u8[i]) & 255] ^ (c >>> 8); return (c ^ 0xFFFFFFFF) >>> 0; }
export function zip(files) { // [{name, data: Uint8Array|string}]
  const enc = new TextEncoder(), parts = [], central = [];
  let off = 0;
  for (const f of files) {
    const data = typeof f.data === 'string' ? enc.encode(f.data) : f.data, name = enc.encode(f.name), crc = crc32(data);
    const lh = new DataView(new ArrayBuffer(30));
    lh.setUint32(0, 0x04034b50, true); lh.setUint16(4, 20, true); lh.setUint16(8, 0, true);
    lh.setUint32(14, crc, true); lh.setUint32(18, data.length, true); lh.setUint32(22, data.length, true); lh.setUint16(26, name.length, true);
    parts.push(new Uint8Array(lh.buffer), name, data);
    const ch = new DataView(new ArrayBuffer(46));
    ch.setUint32(0, 0x02014b50, true); ch.setUint16(4, 20, true); ch.setUint16(6, 20, true);
    ch.setUint32(16, crc, true); ch.setUint32(20, data.length, true); ch.setUint32(24, data.length, true); ch.setUint16(28, name.length, true); ch.setUint32(42, off, true);
    central.push(new Uint8Array(ch.buffer), name);
    off += 30 + name.length + data.length;
  }
  const csize = central.reduce((s, p) => s + p.length, 0), end = new DataView(new ArrayBuffer(22));
  end.setUint32(0, 0x06054b50, true); end.setUint16(8, files.length, true); end.setUint16(10, files.length, true);
  end.setUint32(12, csize, true); end.setUint32(16, off, true);
  return new Blob([...parts, ...central, new Uint8Array(end.buffer)], { type: 'application/zip' });
}

/* ---------- ground truth: read truth.json, compare, score ---------- */
// Accepts the keys written by tools/make_test_inputs.py (afm_shift_um, eds_shift_um),
// the built-in sample download (afm_shift_px + pixel_um) and the AI prompt (afm_shift_um).
export function normalizeTruth(j, n = N) {
  if (!j || typeof j !== 'object') throw new Error('truth.json is not a JSON object');
  const fieldUm = Number(j.field_um) > 0 ? Number(j.field_um) : null;
  const pxUm = Number(j.pixel_um) > 0 ? Number(j.pixel_um) : null;
  const vec = v => Array.isArray(v) && v.length === 2 && v.every(x => Number.isFinite(+x)) ? v.map(Number) : null;
  const pick = (um, px, wb) => {
    if (vec(j[um])) return vec(j[um]);
    if (vec(j[px]) && pxUm) return vec(j[px]).map(v => v * pxUm);
    if (vec(j[wb]) && fieldUm) return vec(j[wb]).map(v => v * fieldUm / n);
    return null;
  };
  const t = { afmUm: pick('afm_shift_um', 'afm_shift_px', 'afm_shift_workbench_px'), edsUm: pick('eds_shift_um', 'eds_shift_px', 'eds_shift_workbench_px'),
    fieldUm, afmFieldUm: Number(j.afm_field_um) > 0 ? Number(j.afm_field_um) : null, scenario: typeof j.scenario === 'string' ? j.scenario.slice(0, 80) : null };
  if (!t.afmUm && !t.edsUm) throw new Error('truth.json has no afm_shift_um or eds_shift_um');
  return t;
}
// Heavy/light phase map: BSD brightness smoothed by 1 px (removes single-pixel noise flips;
// phase accuracy 0.993 -> 0.999 on the tuning phantoms), split at the Otsu threshold.
// Noisy BSD (19 Dec 2026): 'auto' widens the box to the image's own noise. The noise of the
// flattened brightness (Immerkaer) over the step between the two Otsu classes is divided by the
// box width 2r + 1, and r is the smallest radius (1..6 px) that brings it under PHASE_NOISE_TARGET.
// Dev seeds (tools/workbench_stress.html): clean images keep r = 1 (ratio ~0.05); quadrant noise
// 0.4 / 0.7 / 1.0 phase accuracy 0.90 / 0.81 / 0.73 -> 0.97 / 0.98 / 0.97. docs/WORKBENCH_STRESS.md s.8.
export const PHASE_SMOOTH = 'auto';
export const PHASE_NOISE_TARGET = 0.06, PHASE_MAX_SMOOTH = 6;
export function phaseNoiseRatio(c0, n = N) {
  const b = blur(c0, 1, n), t = otsu(b); let s1 = 0, n1 = 0, s0 = 0, n0 = 0;
  for (let i = 0; i < n * n; i++) { if (!Number.isFinite(c0[i])) continue; if (b[i] > t) { s1 += c0[i]; n1++; } else { s0 += c0[i]; n0++; } }
  const d = Math.abs(s1 / Math.max(n1, 1) - s0 / Math.max(n0, 1));
  return d > 0 ? noiseSigma(c0, n) / d : 0;
}
export function phaseSmoothRadius(c0, n = N) {
  const r = Math.ceil((phaseNoiseRatio(c0, n) / PHASE_NOISE_TARGET - 1) / 2);
  return Math.min(PHASE_MAX_SMOOTH, Math.max(1, Number.isFinite(r) ? r : 1));
}
// Uneven brightness across the field (detector shading, a tilted or curved sample) moves the
// phase split from one side of the image to the other. The fix models log brightness as
// (phase step) x (heavy-phase label) + a smooth quadratic trend, fitted jointly and iterated with
// the Otsu split, and divides out only the trend. Fitting the trend alone (without the label) also
// took out real large grains (clean phantoms 1.000 -> 0.974), so the label term is required.
export const PHASE_FLATTEN = true;
// The fit is iterated from a first split, and a plain Otsu split of strongly shaded brightness follows
// the shading rather than the phases; the fit can then settle on the wrong answer (stress held-out:
// phase 0.818 shading, 0.834 combined). So it is also started from splits of the image relative to
// its 32 px and 64 px neighbourhood, and the start whose joint model leaves the smallest residual is
// kept (model selection by fit). A high-pass start on its own was worse on clean images (worst
// 1.000 -> 0.93), which the residual rule avoids: 20 dev seeds, shading 0.984 -> 0.9999 (worst
// 0.928 -> 1.000), every other condition unchanged.
export const PHASE_STARTS = [32, 64];
export function flattenShading(comp, n = N, iters = 3) {
  const s = stats(comp);
  if (!(s.min > 0)) return comp; // not a positive intensity image: leave it
  const L = new Float32Array(n * n); for (let i = 0; i < n * n; i++) L[i] = Math.log(comp[i]);
  const bx = i => (i % n) / n - 0.5, by = i => Math.floor(i / n) / n - 0.5;
  const trend = [bx, by, i => bx(i) ** 2, i => bx(i) * by(i), i => by(i) ** 2];
  const split = img => { const sm = blur(img, 1, n), t = otsu(sm), lab = new Uint8Array(n * n); for (let i = 0; i < n * n; i++) lab[i] = sm[i] > t ? 1 : 0; return lab; };
  const fitFrom = lab => {
    let cur = L, rss = Infinity;
    for (let it = 0; it < iters; it++) {
      const c = lsq([() => 1, i => lab[i], ...trend], L, () => true, n), o = new Float32Array(n * n); rss = 0;
      for (let i = 0; i < n * n; i++) { let v = 0; for (let j = 0; j < 5; j++) v += c[j + 2] * trend[j](i); o[i] = L[i] - v; const r = o[i] - c[0] - c[1] * lab[i]; rss += r * r; }
      cur = o; lab = split(cur);
    }
    return { cur, rss };
  };
  const starts = [L, ...PHASE_STARTS.map(R => { const lo = blur(L, R, n), h = new Float32Array(n * n); for (let i = 0; i < n * n; i++) h[i] = L[i] - lo[i]; return h; })];
  let best = null; for (const st of starts) { const f = fitFrom(split(st)); if (!best || f.rss < best.rss - 1e-9) best = f; }
  const o = new Float32Array(n * n); for (let i = 0; i < n * n; i++) o[i] = Math.exp(best.cur[i]);
  return o;
}
// One phase or two (section 40). If the whole field is one phase, the smoothed brightness varies only by its noise, and
// the Otsu split cuts that noise in two: half the pixels wrong. rho = the smoothed image's spread / the spread its noise
// alone would give (Immerkaer noise of the flattened image / (2r + 1) for the r px box). One phase gives rho 0.99-1.03 on
// the stress phantoms (0.97-1.10 with 20-40 % shading, via the trend-only check below); two phases at least 2.08 on every
// stress input, 1.52 with 3 % heavy phase at quadrant noise 0.7, 1.18-1.33 at noise 3.0 (3x the worst stress input).
// Below maxRho (1.25, between 1.10 and 1.52) the field is called one phase and
// the map is empty (all light). Texture of a real one-phase sample (channelling, topography) raises rho, so such a field
// stays split as before; only "nothing but noise" is called one phase. Which phase it is cannot be told from BSD alone.
// Section 41: SEM scan-line streaks on a one-phase field add line-to-line contrast (rho 4.7-14), so a third candidate takes
// each row's mean off (after the quadratic trend). Used only when it lowers rho by rowGain (15 %) or more: on two-phase
// fields it lowers rho by 1-8 % (the grains also set row means), on streaked one-phase fields by 4x or more.
// Section 42: detectors with unequal gains (+-10 % is common) leave part of the surface relief in their sum, which raised
// rho on one-phase fields to 1.3-1.7 (3 free detectors: 3 of 6 split; 4 quadrants: 4 of 12). When the BSD slopes are
// known, a fourth candidate takes the part of log(comp) that follows the slopes off (least squares on sx, sy). It is
// used for the one-phase test only, never for the map (on two-phase maps it would cost up to 0.2 % of pixels, since
// phase boundaries carry relief), and only when it lowers rho by reliefGain (10 %) or more; on two-phase fields it
// moves rho by 2 % or less.
export const PHASE_SINGLE = { on: true, maxRho: 1.25, trend: 6, rows: true, rowGain: 1.15, relief: true, reliefGain: 1.1 };
export function reliefOff(comp, sx, sy, n = N) { // comp / exp(a sx + b sy): a, b fitted on log(comp) jointly with a quadratic
  // trend (1, x, y, x², xy, y²), which stays in. Fitting the slopes alone let detector shading that happens to follow the sample's
  // large-scale tilt bias a and b (one phase, 10 % gains + 20 % shading: rho 1.35-3.2 instead of 0.99-1.06).
  const L = new Float64Array(n * n); for (let i = 0; i < n * n; i++) L[i] = Math.log(Math.max(1e-30, comp[i]));
  const K = 8, M = Array.from({ length: K }, () => new Float64Array(K + 1)), f = new Float64Array(K);
  for (let y = 0; y < n; y++) { const Y = 2 * y / (n - 1) - 1; for (let x = 0; x < n; x++) { const i = y * n + x, X = 2 * x / (n - 1) - 1;
    if (!Number.isFinite(sx[i] + sy[i] + L[i])) continue;
    f[0] = sx[i]; f[1] = sy[i]; f[2] = 1; f[3] = X; f[4] = Y; f[5] = X * X; f[6] = X * Y; f[7] = Y * Y;
    for (let j = 0; j < K; j++) { for (let l = 0; l < K; l++) M[j][l] += f[j] * f[l]; M[j][K] += f[j] * L[i]; } } }
  for (let i = 0; i < K; i++) { let p = i; for (let k = i + 1; k < K; k++) if (Math.abs(M[k][i]) > Math.abs(M[p][i])) p = k; [M[i], M[p]] = [M[p], M[i]];
    if (!(Math.abs(M[i][i]) > 1e-30)) { const o = new Float32Array(n * n); o.set(comp); return o; }
    for (let k = i + 1; k < K; k++) { const q = M[k][i] / M[i][i]; for (let j = i; j <= K; j++) M[k][j] -= q * M[i][j]; } }
  const c = new Float64Array(K); for (let i = K - 1; i >= 0; i--) { let t = M[i][K]; for (let j = i + 1; j < K; j++) t -= M[i][j] * c[j]; c[i] = t / M[i][i]; }
  const o = new Float32Array(n * n); for (let i = 0; i < n * n; i++) o[i] = Math.exp(L[i] - c[0] * sx[i] - c[1] * sy[i]);
  return o;
}
export function rowMeansOff(a, n = N) { // each row's mean replaced by the image mean (scan-line streaks along x)
  const m = new Float64Array(n); let g = 0;
  for (let y = 0; y < n; y++) { let s = 0; for (let x = 0; x < n; x++) s += a[y * n + x]; m[y] = s / n; g += m[y] / n; }
  const o = new Float32Array(n * n); for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) o[y * n + x] = a[y * n + x] - m[y] + g;
  return o;
}
export function detrendQuad(a, n = N) { // least-squares quadratic surface taken off (1, x, y, x², xy, y²; coordinates in [-1, 1])
  const B = (x, y) => [1, x, y, x * x, x * y, y * y], M = Array.from({ length: 6 }, () => new Float64Array(6)), v = new Float64Array(6);
  for (let y = 0; y < n; y += 2) for (let x = 0; x < n; x += 2) { const b = B(2 * x / (n - 1) - 1, 2 * y / (n - 1) - 1), z = a[y * n + x];
    for (let i = 0; i < 6; i++) { v[i] += b[i] * z; for (let j = 0; j < 6; j++) M[i][j] += b[i] * b[j]; } }
  for (let i = 0; i < 6; i++) { let p = i; for (let k = i + 1; k < 6; k++) if (Math.abs(M[k][i]) > Math.abs(M[p][i])) p = k; [M[i], M[p]] = [M[p], M[i]]; [v[i], v[p]] = [v[p], v[i]];
    for (let k = i + 1; k < 6; k++) { const f = M[k][i] / M[i][i]; for (let j = i; j < 6; j++) M[k][j] -= f * M[i][j]; v[k] -= f * v[i]; } }
  const c = new Float64Array(6); for (let i = 5; i >= 0; i--) { let s = v[i]; for (let j = i + 1; j < 6; j++) s -= M[i][j] * c[j]; c[i] = s / M[i][i]; }
  const o = new Float32Array(n * n); for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) { const b = B(2 * x / (n - 1) - 1, 2 * y / (n - 1) - 1); let f = 0; for (let i = 0; i < 6; i++) f += c[i] * b[i]; o[y * n + x] = a[y * n + x] - f; }
  return o;
}
export function phaseMap(comp, n = N, smooth = PHASE_SMOOTH, flatten = PHASE_FLATTEN, single = PHASE_SINGLE, slopes = null) {
  const c0 = flatten ? flattenShading(comp, n) : comp;
  const r = smooth === 'auto' ? phaseSmoothRadius(c0, n) : smooth;
  const c = r ? blur(c0, r, n) : c0, t = otsu(c), m = new Uint8Array(n * n);
  const rhoOf = (img, im0) => stats(img).std / ((noiseSigma(im0, n) / (2 * r + 1)) || 1e-30);
  let rho = rhoOf(c, c0);
  if (single && single.trend && rho < single.trend) { // also with only a smooth (quadratic) trend taken off: detector shading on a
    // one-phase field survives the joint phase+trend fit (the fit splits the noise into two labels and keeps part of the trend)
    const t2 = detrendQuad(comp, n), c2 = r ? blur(t2, r, n) : t2; rho = Math.min(rho, rhoOf(c2, t2)); }
  m.rows = false;
  if (single && single.rows) { const t3 = rowMeansOff(detrendQuad(comp, n), n), c3 = r ? blur(t3, r, n) : t3, rr = rhoOf(c3, t3);
    if (rr * (single.rowGain || 1) <= rho) { rho = rr; m.rows = true; } }
  m.relief = false;
  if (single && single.relief && slopes && slopes.sx && slopes.sy && stats(comp).min > 0) { // section 42: relief left in by unequal detector gains
    const alt = phaseMap(reliefOff(comp, slopes.sx, slopes.sy, n), n, smooth, flatten, { ...single, relief: false }, null);
    if (alt.rho * (single.reliefGain || 1) <= rho) { rho = alt.rho; m.relief = true; m.rows = alt.rows; } }
  m.smoothPx = r; m.rho = rho; m.single = !!(single && single.on && rho < single.maxRho);
  if (!m.single) for (let i = 0; i < n * n; i++) m[i] = c[i] > t ? 1 : 0;
  return m;
}
export function otsu(a) {
  const { min, max } = stats(a), bins = 256, h = new Float64Array(bins);
  for (const v of a) if (Number.isFinite(v)) h[Math.min(bins - 1, Math.floor((v - min) / ((max - min) || 1) * bins))]++;
  let tot = 0, sum = 0; for (let i = 0; i < bins; i++) { tot += h[i]; sum += i * h[i]; }
  let wB = 0, sB = 0, best = -1, thr = 0;
  for (let i = 0; i < bins; i++) {
    wB += h[i]; if (!wB) continue; const wF = tot - wB; if (!wF) break;
    sB += i * h[i]; const mB = sB / wB, mF = (sum - sB) / wF, v = wB * wF * (mB - mF) ** 2;
    if (v > best) { best = v; thr = i; }
  }
  return min + (thr + 1) / bins * (max - min);
}
// Registration passes within 1 grid pixel; height and AFM-placement pass at r >= 0.9;
// composition passes at >= 90 % of pixels in the right phase.
// Each check also gets a 0..1 score: registration 1 - error / (2 x tolerance), floored at 0
// (1 = exact, 0.5 = at the tolerance); height r (floored at 0); composition the share of pixels right.
export function compareTruth({ px, pxY = px, afm, eds, truth, bsdHeight, afmAligned, afmMask, comp, compSlopes = null, trueHeight, trueComp, phaseSmooth = PHASE_SMOOTH, phaseFlatten = PHASE_FLATTEN }, n = N) {
  const checks = [], tol = px;
  const reg = (name, found, want) => {
    if (!want) return;
    if (!found) { checks.push({ name, kind: 'registration', note: 'no channel with this role was loaded', pass: false, score: 0, missing: true }); return; }
    const err = Math.hypot(found[0] - want[0], found[1] - want[1]), errPx = Math.hypot((found[0] - want[0]) / px, (found[1] - want[1]) / pxY);
    const mf = Math.hypot(...found), mw = Math.hypot(...want);
    checks.push({ name, kind: 'registration', found, truth: want, error: err, unit: 'µm', errorPx: errPx, tolerance: tol,
      factor: mw > 1e-9 ? mf / mw : null, pass: errPx <= 1, score: Math.max(0, 1 - errPx / 2) });
  };
  reg('AFM offset', afm, truth.afmUm);
  reg('EDS offset', eds, truth.edsUm);
  const inner = new Uint8Array(n * n);
  for (let y = 8; y < n - 8; y++) for (let x = 8; x < n - 8; x++) inner[y * n + x] = 1;
  // Tilt is not recoverable (BSD integration and AFM levelling both remove it), so level the truth the same way.
  const th = trueHeight ? planeLevel(trueHeight, n) : null;
  if (th && bsdHeight) {
    const f = fitHeight(bsdHeight, th, inner, n);
    checks.push({ name: 'BSD height vs true height', kind: 'height', found: f.r, error: f.rmse, unit: 'nm', relief: f.relief,
      relError: f.rmse / (f.relief || 1), pass: f.r >= 0.9, score: Math.max(0, f.r), note: 'after the best linear scale, both plane-levelled' });
  }
  if (th && afmAligned) {
    const m = new Uint8Array(n * n); for (let i = 0; i < n * n; i++) m[i] = inner[i] && (!afmMask || afmMask[i]) ? 1 : 0;
    const f = fitHeight(afmAligned, th, m, n);
    checks.push({ name: 'AFM after registration vs true height', kind: 'height', found: f.r, error: f.rmse, unit: 'nm', relief: f.relief,
      relError: f.rmse / (f.relief || 1), pass: f.r >= 0.9, score: Math.max(0, f.r), note: 'checks the placement and the plane levelling' });
  }
  if (trueComp && comp) {
    const pm = phaseMap(comp, n, phaseSmooth, phaseFlatten, PHASE_SINGLE, compSlopes), tt = 0.5 * (stats(trueComp).min + stats(trueComp).max);
    let ok = 0, k = 0, inter = 0, uni = 0, np = 0, nt = 0;
    for (let i = 0; i < n * n; i++) if (inner[i]) {
      const a = pm[i] === 1, b = trueComp[i] > tt; k++; if (a === b) ok++; if (a && b) inter++; if (a || b) uni++; if (a) np++; if (b) nt++;
    }
    const acc = ok / k, precision = np ? inter / np : 1, recall = nt ? inter / nt : 1;
    checks.push({ name: 'Heavy phase from BSD vs true phase', kind: 'composition', found: acc, iou: uni ? inter / uni : 1, unit: '%',
      precision, recall, f1: precision + recall ? 2 * precision * recall / (precision + recall) : 0,
      pass: acc >= 0.9, score: acc, note: pm.single ? `one phase found: the smoothed brightness${pm.rows ? ' (scan-line means taken off)' : ''}${pm.relief ? ' (relief from unequal detector gains taken off)' : ''} varies ${pm.rho.toFixed(2)}× what its noise alone gives (under ${PHASE_SINGLE.maxRho}), so no split` : `BSD brightness smoothed ${pm.smoothPx} px (set by its noise), split at the Otsu threshold` });
  }
  const scored = checks.filter(c => !c.missing);
  const passed = checks.filter(c => c.pass).length;
  return { checks, passed, total: checks.length, correctness: checks.length ? passed / checks.length : null,
    accuracy: scored.length ? scored.reduce((s, c) => s + c.score, 0) / scored.length : null, tolerancePx: 1, toleranceUm: tol };
}

/* ---------- read a .zip (stored or deflate) in the browser ---------- */
export async function unzip(buf) {
  const dv = new DataView(buf), u8 = new Uint8Array(buf);
  let e = -1;
  for (let i = u8.length - 22; i >= Math.max(0, u8.length - 65557); i--) if (dv.getUint32(i, true) === 0x06054b50) { e = i; break; }
  if (e < 0) throw new Error('not a zip file');
  const count = dv.getUint16(e + 10, true); let p = dv.getUint32(e + 16, true);
  const out = [], dec = new TextDecoder();
  for (let k = 0; k < count; k++) {
    if (dv.getUint32(p, true) !== 0x02014b50) throw new Error('damaged zip directory');
    const method = dv.getUint16(p + 10, true), csize = dv.getUint32(p + 20, true), nlen = dv.getUint16(p + 28, true);
    const xlen = dv.getUint16(p + 30, true), clen = dv.getUint16(p + 32, true), loc = dv.getUint32(p + 42, true);
    const name = dec.decode(u8.subarray(p + 46, p + 46 + nlen));
    p += 46 + nlen + xlen + clen;
    if (name.endsWith('/')) continue;
    const start = loc + 30 + dv.getUint16(loc + 26, true) + dv.getUint16(loc + 28, true), raw = u8.slice(start, start + csize);
    let data;
    if (method === 0) data = raw;
    else if (method === 8) data = new Uint8Array(await new Response(new Blob([raw]).stream().pipeThrough(new DecompressionStream('deflate-raw'))).arrayBuffer());
    else throw new Error(`${name}: zip compression method ${method} is not supported`);
    out.push({ name, data });
  }
  return out;
}

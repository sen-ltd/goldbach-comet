import './style.css';
import { C2, hlIntegral, isPrimeTD, primesUpTo, sieve } from './goldbach.ts';
import PJ from '../runs/page.json';

type Check = { claim: string; result: string; ok: boolean };
type Page = {
  census: {
    limit: number;
    ms: number;
    threads: number;
    steps: number;
    evens: number;
    records: [number, number, boolean][];
    hist: [number, number][];
    oeisTerms: number;
  };
  fft: {
    lg: number;
    fftMs: number;
    sieveMs: number;
    maxRoundErr: number;
    hl: { samples: number; from: number; min: { n: number; ratio: number }; max: { n: number; ratio: number } };
    smallest: { k: number; last: number }[];
    lastFew: { k: number; last: number }[];
    minCountTopHalf: number;
    a954: { terms: number; mismatches: number };
  };
  comet: { top: number; cols: number; bands: { min: number[]; max: number[] }[] };
  checks: Check[];
};
const P = PJ as unknown as Page;

const $ = (id: string) => document.getElementById(id)!;
const fmt = (n: number) => n.toLocaleString('en-US');
const BAND = ['#338ced', '#e76624', '#00a888'];
const HL = '#d9b45a';
const FACTORS = [1, 2, 8 / 3];
const band = (n: number) => (n % 3 ? 0 : n % 5 ? 1 : 2);

// ------------------------------------------------------------------ comet data (FFT in a worker)
const worker = new Worker(new URL('./comet.worker.ts', import.meta.url), { type: 'module' });
let reqId = 0;
let M = 1 << 20;
let ordered: Uint32Array | null = null;
let singular: Float64Array | null = null;
let fftMs = 0;
let far = false;

/** singular factor of every even n < M by a sieve over odd primes. */
function singularAll(m: number): Float64Array {
  const f = new Float64Array(m).fill(1);
  const s = sieve(m);
  for (let p = 3; p < m; p += 2) {
    if (!s[p]) continue;
    const g = (p - 1) / (p - 2);
    for (let n = 2 * p; n < m; n += 2 * p) f[n] *= g;
  }
  return f;
}

/** I(n) = ∫ dt / (ln t ln(n - t)) interpolated on a log grid (smooth, so 256 knots are plenty). */
const knots: [number, number][] = [];
for (let i = 0; i <= 256; i++) {
  const n = Math.exp(Math.log(8) + (i / 256) * (Math.log(2 ** 25) - Math.log(8)));
  knots.push([n, hlIntegral(n, 200)]);
}
function integral(n: number): number {
  if (n <= 8) return hlIntegral(n, 50);
  const t = ((Math.log(n) - Math.log(8)) / (Math.log(2 ** 25) - Math.log(8))) * 256;
  const i = Math.min(255, Math.floor(t));
  const a = knots[i], b = knots[i + 1];
  const u = (n - a[0]) / (b[0] - a[0]);
  return a[1] + u * (b[1] - a[1]);
}
const predicted = (n: number, f: number) => 2 * C2 * f * integral(n);

function request() {
  far = ($('selM') as HTMLSelectElement).value === 'far';
  if (far) {
    draw();
    return;
  }
  M = Number(($('selM') as HTMLSelectElement).value);
  $('cometInfo').textContent = `FFT of length ${fmt(M)} running in a Web Worker…`;
  worker.postMessage({ id: ++reqId, M });
}
worker.onmessage = (e: MessageEvent<{ id: number; M: number; ordered: Uint32Array; maxRoundErr: number; ms: number }>) => {
  if (e.data.id !== reqId) return;
  ordered = e.data.ordered;
  fftMs = e.data.ms;
  singular = singularAll(e.data.M);
  $('cometInfo').innerHTML =
    `${fmt(e.data.M / 2 - 2)} even numbers counted by one FFT of length ${fmt(e.data.M)} in <b>${fftMs.toFixed(0)} ms</b> ` +
    `(largest rounding error ${e.data.maxRoundErr.toExponential(1)}, so every count is exact). Hover for a number, click to split it.`;
  draw();
};

// ------------------------------------------------------------------ drawing
const cv = $('comet') as HTMLCanvasElement;
const ctx = cv.getContext('2d', { willReadFrequently: true })!;
const PAD = { l: 100, r: 20, t: 16, b: 40 };
let view = { xmax: 1, ymax: 1, ratio: false };

function axes(xmax: number, ymax: number, ratio: boolean) {
  const W = cv.width, H = cv.height;
  ctx.strokeStyle = '#2b2e34';
  ctx.fillStyle = '#9c9fa6';
  ctx.font = '20px ui-monospace, Menlo, monospace';
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const y = H - PAD.b - ((H - PAD.t - PAD.b) * i) / 4;
    ctx.beginPath();
    ctx.moveTo(PAD.l, y);
    ctx.lineTo(W - PAD.r, y);
    ctx.stroke();
    const v = (ymax * i) / 4;
    ctx.textAlign = 'right';
    ctx.fillText(ratio ? v.toFixed(2) : fmt(Math.round(v)), PAD.l - 6, y + 6);
  }
  for (let i = 0; i <= 4; i++) {
    const x = PAD.l + ((W - PAD.l - PAD.r) * i) / 4;
    ctx.textAlign = i === 0 ? 'left' : i === 4 ? 'right' : 'center';
    ctx.fillText(fmt(Math.round((xmax * i) / 4)), x, H - 8);
  }
}

function draw() {
  const W = cv.width, H = cv.height;
  ctx.fillStyle = '#101114';
  ctx.fillRect(0, 0, W, H);
  const ratio = ($('chkRatio') as HTMLInputElement).checked;
  const showHL = ($('chkHL') as HTMLInputElement).checked;
  const pw = W - PAD.l - PAD.r, ph = H - PAD.t - PAD.b;
  if (far) {
    const C = P.comet;
    let ymax = 0;
    for (const b of C.bands) for (const v of b.max) ymax = Math.max(ymax, v);
    ymax *= 1.04;
    view = { xmax: C.top, ymax, ratio: false };
    axes(C.top, ymax, false);
    C.bands.forEach((b, bi) => {
      ctx.strokeStyle = BAND[bi];
      ctx.lineWidth = pw / C.cols + 0.4;
      for (let c = 0; c < C.cols; c++) {
        if (!b.max[c]) continue;
        const x = PAD.l + ((c + 0.5) / C.cols) * pw;
        ctx.beginPath();
        ctx.moveTo(x, PAD.t + ph * (1 - b.min[c] / ymax));
        ctx.lineTo(x, PAD.t + ph * (1 - b.max[c] / ymax) - 0.5);
        ctx.stroke();
      }
    });
    if (showHL) hlCurves(C.top, ymax);
    $('cometInfo').innerHTML =
      `Every even n below 2<sup>24</sup> = ${fmt(C.top)}, counted by the 2<sup>26</sup> FFT of <code>tools/fft.mts</code>: ` +
      `each pixel column shows the smallest and largest count of each stripe. The tops overlap (n = 2·5·7·11·13·17 has no factor 3 but a singular factor of 2.07), but each lower edge follows its own dashed curve.`;
    return;
  }
  if (!ordered || !singular) return;
  const n0 = 6;
  let ymax = 0;
  const yOf = (n: number) => (ratio ? ordered![n / 2] / predicted(n, singular![n]) : ordered![n / 2]);
  if (ratio) ymax = 1.6;
  else for (let n = n0; n < M; n += 2) ymax = Math.max(ymax, ordered[n / 2]);
  ymax *= ratio ? 1 : 1.04;
  view = { xmax: M, ymax, ratio };
  axes(M, ymax, ratio);
  const img = ctx.getImageData(0, 0, W, H);
  const d = img.data;
  const rgb = BAND.map((h) => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)]);
  for (let pass = 0; pass < 3; pass++)
    for (let n = n0; n < M; n += 2) {
      // band 0 first, then 1, then 2: the rarer stripes on top
      const b = band(n);
      if (b !== pass) continue;
      const v = yOf(n);
      const x = Math.round(PAD.l + (n / M) * pw);
      const y = Math.round(PAD.t + ph * (1 - v / ymax));
      if (y < PAD.t || y >= H - PAD.b) continue;
      const o = (y * W + x) * 4;
      const c = rgb[b];
      d[o] = c[0]; d[o + 1] = c[1]; d[o + 2] = c[2]; d[o + 3] = 255;
    }
  ctx.putImageData(img, 0, 0);
  if (showHL) {
    if (ratio) {
      ctx.strokeStyle = HL;
      ctx.lineWidth = 2;
      const y = PAD.t + ph * (1 - 1 / ymax);
      ctx.beginPath();
      ctx.moveTo(PAD.l, y);
      ctx.lineTo(W - PAD.r, y);
      ctx.stroke();
    } else hlCurves(M, ymax);
  }
}

function hlCurves(xmax: number, ymax: number) {
  const W = cv.width, H = cv.height;
  const pw = W - PAD.l - PAD.r, ph = H - PAD.t - PAD.b;
  for (const f of FACTORS) {
    ctx.beginPath();
    for (let i = 1; i <= 200; i++) {
      const n = (xmax * i) / 200;
      const x = PAD.l + (n / xmax) * pw;
      const y = PAD.t + ph * (1 - predicted(n, f) / ymax);
      if (i === 1) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.setLineDash([]);
    ctx.strokeStyle = '#101114';
    ctx.lineWidth = 8;
    ctx.stroke();
    ctx.setLineDash([14, 8]);
    ctx.strokeStyle = HL;
    ctx.lineWidth = 4;
    ctx.stroke();
  }
  ctx.setLineDash([]);
}

function nAt(ev: MouseEvent): number | null {
  const r = cv.getBoundingClientRect();
  const x = ((ev.clientX - r.left) / r.width) * cv.width;
  const pw = cv.width - PAD.l - PAD.r;
  const t = (x - PAD.l) / pw;
  if (t < 0 || t > 1) return null;
  let n = Math.round((t * view.xmax) / 2) * 2;
  if (n < 4) n = 4;
  if (n >= view.xmax) n = view.xmax - 2;
  return n;
}
cv.addEventListener('mousemove', (ev) => {
  const tip = $('tip');
  const n = nAt(ev);
  if (n === null || far || !ordered || !singular) {
    tip.style.display = 'none';
    return;
  }
  const r = ordered[n / 2];
  const hl = predicted(n, singular[n]);
  tip.innerHTML = `n = ${fmt(n)}<br>ordered pairs ${fmt(r)}<br>prediction ${fmt(Math.round(hl))} (×${singular[n].toFixed(3)})<br>ratio ${(r / hl).toFixed(3)}`;
  tip.style.display = 'block';
  tip.style.left = ev.clientX + 14 + 'px';
  tip.style.top = ev.clientY + 14 + 'px';
});
cv.addEventListener('mouseleave', () => ($('tip').style.display = 'none'));
cv.addEventListener('click', (ev) => {
  const n = nAt(ev);
  if (n !== null && !far) split(n);
});
$('selM').addEventListener('change', request);
$('chkHL').addEventListener('change', draw);
$('chkRatio').addEventListener('change', draw);

// ------------------------------------------------------------------ split a number
const SMALL = primesUpTo(20000).filter((p) => p > 2);
let localSieve: Uint8Array | null = null;
const recs = P.census.records;
let recIdx = recs.length - 1;

function parseN(s: string): number {
  const t = s.replace(/[,_\s]/g, '');
  const v = /^\d+(\.\d+)?e\d+$/i.test(t) ? Number(t) : /^\d+$/.test(t) ? Number(t) : NaN;
  return v;
}

function split(n: number) {
  ($('inpN') as HTMLInputElement).value = String(n);
  const inp = $('inpN') as HTMLInputElement;
  if (!Number.isSafeInteger(n) || n < 4 || n % 2 || n > 1e12) {
    inp.classList.add('bad');
    $('split').innerHTML = `<span class="ng">Enter an even integer from 4 to 10^12.</span>`;
    $('parts').innerHTML = '';
    return;
  }
  inp.classList.remove('bad');
  const t0 = performance.now();
  const isP = (m: number) => (localSieve && m < localSieve.length ? localSieve[m] === 1 : isPrimeTD(m));
  if (n <= 2e7 && (!localSieve || localSieve.length <= n)) localSieve = sieve(Math.max(n, 1 << 21));
  // least prime and the first partitions
  const parts: [number, number][] = [];
  let least = n === 4 ? 2 : 0;
  if (n === 4) parts.push([2, 2]);
  for (let i = 0; i < SMALL.length && parts.length < 24 && SMALL[i] <= n / 2; i++) {
    const p = SMALL[i];
    if (isP(n - p)) {
      parts.push([p, n - p]);
      if (!least) least = p;
    }
  }
  // the count: FFT array, local sieve, or the prediction
  let count: string;
  if (ordered && n < M) {
    const o = ordered[n / 2];
    const un = (o + ((n / 2) % 2 === 1 && isP(n / 2) ? 1 : 0)) / 2 + (n === 4 ? 1 : 0);
    count = `<b>${fmt(un)}</b> partitions (from the comet's FFT)`;
  } else if (localSieve && n < localSieve.length) {
    let c = n === 4 ? 1 : 0;
    for (let p = 3; p <= n / 2; p += 2) if (localSieve[p] && localSieve[n - p]) c++;
    count = `<b>${fmt(c)}</b> partitions (counted directly)`;
  } else {
    let m = n;
    while (m % 2 === 0) m /= 2;
    let f = 1;
    for (let p = 3; p * p <= m; p += 2) if (m % p === 0) { f *= (p - 1) / (p - 2); while (m % p === 0) m /= p; }
    if (m > 1) f *= (m - 1) / (m - 2);
    count = `about <b>${fmt(Math.round(predicted(n, f) / 2))}</b> partitions (Hardy–Littlewood; too many to count here)`;
  }
  const rank = least === 2 ? 1 : SMALL.indexOf(least) + 2;
  const rec = recs.find(([rn]) => rn === n);
  $('split').innerHTML =
    `<div><span class="big">${fmt(n)} = ${least} + ${fmt(n - least)}</span></div>` +
    `<div class="small dim">least Goldbach prime p(n) = <b>${least}</b>, the ${rank}${['th', 'st', 'nd', 'rd'][rank % 10 > 3 || [11, 12, 13].includes(rank % 100) ? 0 : rank % 10]} prime · ${count} · ${(performance.now() - t0).toFixed(0)} ms` +
    (rec ? ` · <span class="ok">a record: no smaller even number needs a prime this large</span>` : '') +
    `</div>`;
  $('parts').innerHTML = parts.map(([p, q], i) => `<span class="pp${i === 0 ? ' first' : ''}">${p} + ${fmt(q)}</span>`).join('') + (parts.length === 24 ? ' …' : '');
}
$('btnGo').addEventListener('click', () => split(parseN(($('inpN') as HTMLInputElement).value)));
$('inpN').addEventListener('keydown', (e) => {
  if ((e as KeyboardEvent).key === 'Enter') split(parseN(($('inpN') as HTMLInputElement).value));
});
$('btnRand').addEventListener('click', () => {
  const e = 6 + Math.random() * 6;
  split(Math.round(10 ** e / 2) * 2);
});
$('btnRec').addEventListener('click', () => {
  split(recs[recIdx][0]);
  recIdx = (recIdx - 1 + recs.length) % recs.length;
});

// ------------------------------------------------------------------ census side
function censusPanel() {
  const C = P.census;
  $('limTxt').textContent = fmt(C.limit);
  $('censusHead').innerHTML =
    `<p>p(n) = the least prime p with n − p prime, for <b>all ${fmt(C.evens)}</b> even n &lt; ${fmt(C.limit)}: ` +
    `${(C.ms / 60000).toFixed(1)} min on ${C.threads} worker threads (segmented sieve + a bitset of the undecided n). ` +
    `A <i>record</i> is an n whose p(n) is larger than for every smaller n. All ${C.records.length} records agree with OEIS ` +
    `A025018 / A025019 (Oliveira e Silva).</p>`;
  $('recTab').innerHTML =
    `<table><tr><th>#</th><th>n</th><th>p(n)</th><th></th></tr>` +
    C.records
      .map(([n, p, ok], i) => `<tr><td>${i + 1}</td><td class="num rec" data-n="${n}">${fmt(n)}</td><td class="num">${p}</td><td>${ok ? '<span class="ok">✓</span>' : '<span class="ng">✗</span>'}</td></tr>`)
      .join('') +
    `</table>`;
  $('recTab').addEventListener('click', (e) => {
    const t = (e.target as HTMLElement).closest('td.rec') as HTMLElement | null;
    if (t) split(Number(t.dataset.n));
  });

  // histogram
  const total = C.evens;
  const top = C.hist.slice(0, 20);
  const rest = C.hist.slice(20).reduce((a, [, c]) => a + c, 0);
  const rows: [string, number][] = [...top.map(([p, c]) => [String(p), c] as [string, number]), ['> ' + top[top.length - 1][0], rest]];
  const W = 640, rowH = 22, H = rows.length * rowH + 8;
  const max = Math.max(...rows.map(([, c]) => c));
  $('histChart').innerHTML =
    `<svg class="bars" viewBox="0 0 ${W} ${H}">` +
    rows
      .map(([lab, c], i) => {
        const y = 4 + i * rowH;
        const w = ((W - 170) * c) / max;
        return `<text class="ax" x="40" y="${y + 15}" text-anchor="end">${lab}</text><rect x="48" y="${y + 3}" width="${w.toFixed(1)}" height="${rowH - 7}" rx="3" fill="${i === rows.length - 1 ? '#5b5f68' : '#338ced'}"/><text class="lbl" x="${(54 + w).toFixed(1)}" y="${y + 15}">${((100 * c) / total).toFixed(2)}%</text>`;
      })
      .join('') +
    `</svg>`;
  const biggest = C.hist[C.hist.length - 1];
  const over100 = C.hist.filter(([p]) => p > 100).reduce((a, [, c]) => a + c, 0);
  $('histNote').innerHTML =
    `The least prime is 3 for ${((100 * C.hist[0][1]) / total).toFixed(1)}% of all even numbers and the distribution has a long tail: ` +
    `${fmt(over100)} numbers need a prime above 100, and the largest least prime below ${fmt(C.limit)} is <b>${biggest[0]}</b> (${fmt(biggest[1])} time${biggest[1] > 1 ? 's' : ''}).`;
}

function fftPanel() {
  const F = P.fft;
  $('fftTab').innerHTML =
    `<p class="small">Partition counts of all ${fmt(2 ** F.lg / 2 - 2)} even numbers below 2<sup>${F.lg}</sup> = ${fmt(2 ** F.lg)} by one complex FFT ` +
    `of length 2<sup>${F.lg}</sup> in Node: sieve ${(F.sieveMs / 1000).toFixed(1)} s, convolution ${(F.fftMs / 1000).toFixed(1)} s, ` +
    `largest rounding error ${F.maxRoundErr.toExponential(1)}.</p>` +
    `<table><tr><th>exactly k partitions</th><th>largest even n</th></tr>` +
    [...F.smallest.slice(0, 8), ...F.lastFew].map(({ k, last }) => `<tr><td class="num">${fmt(k)}</td><td class="num">${fmt(last)}</td></tr>`).join('') +
    `</table>` +
    `<p class="small dim">OEIS A000954 lists the largest such n as a conjecture. Below 2<sup>${F.lg}</sup> all ${fmt(F.a954.terms)} listed terms are confirmed ` +
    `(${F.a954.mismatches} mismatches); every even n in [2<sup>${F.lg - 1}</sup>, 2<sup>${F.lg}</sup>) has at least ${fmt(F.minCountTopHalf)} partitions, so a later ` +
    `n with ≤ 5000 would have to break the comet's lower edge by a factor of ${(F.minCountTopHalf / 5000).toFixed(0)}.</p>` +
    `<p class="small dim">Actual ÷ Hardy–Littlewood on ${fmt(F.hl.samples)} sampled n ≥ ${fmt(F.hl.from)}: between ${F.hl.min.ratio.toFixed(3)} and ${F.hl.max.ratio.toFixed(3)}.</p>`;
}

function checksPanel() {
  $('checks').innerHTML = P.checks
    .map((c) => `<div class="chk-row">${c.ok ? '<span class="ok">✓</span>' : '<span class="ng">✗</span>'} <b>${c.claim}</b><br><span class="dim">${c.result}</span></div>`)
    .join('');
}

censusPanel();
fftPanel();
checksPanel();
request();
split(100);
if (location.hash === '#record') split(recs[recs.length - 1][0]);

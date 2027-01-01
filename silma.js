// Tikkapelin silmä: etsii taulun kuvasta ja tunnistaa uudet tikat vertaamalla kuvaa edelliseen.
// Kaikki koot millimetreinä taulun pinnalla, origo häränsilmässä, y alaspäin.
const Eye = (() => {
  const ANG = [-9, 81, 171, 261];// kohdistuspisteet tuplarenkaan ulkoreunalla (5|20, 13|6, 17|3, 8|11)
  const pol = (r, a) => [r * Math.sin(a * Math.PI / 180), -r * Math.cos(a * Math.PI / 180)];
  const REF = ANG.map(a => pol(170, a));

  // Projektiivinen muunnos neljästä pisteparista (a -> b).
  function homography(a, b) {
    const M = [];
    a.forEach(([x, y], i) => { const [u, v] = b[i]; M.push([x, y, 1, 0, 0, 0, -u * x, -u * y, u], [0, 0, 0, x, y, 1, -v * x, -v * y, v]) });
    for (let c = 0; c < 8; c++) {
      let k = c; for (let i = c; i < 8; i++) if (Math.abs(M[i][c]) > Math.abs(M[k][c])) k = i;
      [M[c], M[k]] = [M[k], M[c]];
      for (let i = 0; i < 8; i++) if (i !== c) { const f = M[i][c] / M[c][c]; for (let j = c; j < 9; j++) M[i][j] -= f * M[c][j] }
    }
    const h = M.map((q, i) => q[8] / q[i]);
    return ([x, y]) => { const w = h[6] * x + h[7] * y + 1; return [(h[0] * x + h[1] * y + h[2]) / w, (h[3] * x + h[4] * y + h[5]) / w] };
  }

  // ----- Taulun etsintä: punaisten ja vihreiden kenttien pitää osua malliin -----
  function shrink(m) {
    const w = m.w >> 1, h = m.h >> 1, d = new Float32Array(w * h);
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { const i = 2 * y * m.w + 2 * x; d[y * w + x] = (m.d[i] + m.d[i + 1] + m.d[i + m.w] + m.d[i + m.w + 1]) / 4 }
    return { w, h, d };
  }
  // [x, y, odotettu väri: 1 punainen, -1 vihreä, 0 ei kumpikaan]. Karkea malli etsii, tarkka asettaa reunat.
  const model = (off, on, blank) => { const o = []; for (let s = 0; s < 20; s++) for (const k of [-off, 0, off]) { const c = s % 2 ? -1 : 1, a = s * 18 + k; for (const r of on) o.push([...pol(r, a), c]); for (const r of blank) o.push([...pol(r, a), 0]) } return o };
  const ROUGH = model(6, [163.5, 168.5, 100.5, 105.5], [174, 158, 111, 95]), FINE = model(7.6, [163, 169, 100, 106], [171.6, 160.2, 108.8, 97.2]);
  function fit(m, c, step = 1, M = ROUGH) {
    const H = homography(REF, c); let on = 0, off = 0, n = 0, k = 0;
    for (let i = 0; i < M.length; i += step) {
      const [x, y, s] = M[i], p = H([x, y]), u = Math.floor(p[0]), v = Math.floor(p[1]);
      const q = u >= 0 && v >= 0 && u < m.w && v < m.h ? m.d[v * m.w + u] : 0;
      if (s) { on += s * q; n++ } else { off += Math.abs(q); k++ }
    }
    return on / n - .7 * off / k;
  }
  // Lähtöarvaus väripisteiden jakaumasta: keskipiste ja hajonta kertovat taulun paikan, koon ja vinouden.
  const SPREAD = (() => { const q = [[162, 170], [99, 107], [0, 15.9]]; let n = 0, s = 0; for (const [a, b] of q) { n += b * b - a * a; s += (b ** 4 - a ** 4) / 2 } return s / n / 2 })();// hajonta akselia kohti, mm²
  function guess(m) {
    const px = []; for (let y = 0; y < m.h; y++) for (let x = 0; x < m.w; x++) { const q = Math.abs(m.d[y * m.w + x]); if (q > .4) px.push([x + .5, y + .5, q]) }
    if (px.length < 60) return null;
    let g = null;
    for (let it = 0; it < 25; it++) {// taulun ulkopuoliset väripisteet karsiutuvat kierros kierrokselta
      let n = 0, mx = 0, my = 0, xx = 0, xy = 0, yy = 0;
      for (const [x, y, w] of px) {
        if (g) { const a = x - g.x, b = y - g.y; if ((a * a * g.yy - 2 * a * b * g.xy + b * b * g.xx) / g.det > 178 * 178 / SPREAD) continue }
        n += w; mx += w * x; my += w * y; xx += w * x * x; xy += w * x * y; yy += w * y * y;
      }
      if (n < 30) return null;
      mx /= n; my /= n; const q = { x: mx, y: my, xx: xx / n - mx * mx, xy: xy / n - mx * my, yy: yy / n - my * my }; q.det = q.xx * q.yy - q.xy * q.xy;
      if (!(q.det > 1)) return null;
      const done = g && Math.hypot(q.x - g.x, q.y - g.y) < .02; g = q; if (done) break;
    }
    const k = Math.sqrt(g.det), t = Math.sqrt(g.xx + g.yy + 2 * k), A = (g.xx + k) / t, B = g.xy / t, D = (g.yy + k) / t, f = 1 / Math.sqrt(SPREAD);// hajonnan neliöjuuri
    let b = null;
    for (let r = -20; r <= 20; r++) { const c = ANG.map(a => { const [x, y] = pol(170 * f, a + r); return [g.x + A * x + B * y, g.y + B * x + D * y] }), s = fit(m, c); if (!b || s > b.s) b = { s, c } }
    return b;
  }
  // Lopullinen tarkkuus: renkaiden reunat ja punaisen ja vihreän rajat mitataan kuvasta ja muunnos sovitetaan niihin.
  function refine(m, c) {
    for (let it = 0; it < 8; it++) {
      const H = homography(REF, c), at = (r, a) => {
        const p = H(pol(r, a)), X = p[0] - .5, Y = p[1] - .5, u = Math.floor(X), v = Math.floor(Y); if (u < 0 || v < 0 || u >= m.w - 1 || v >= m.h - 1) return 0;
        const f = X - u, g = Y - v, i = v * m.w + u; return (1 - g) * ((1 - f) * m.d[i] + f * m.d[i + 1]) + g * ((1 - f) * m.d[i + m.w] + f * m.d[i + m.w + 1]);
      };
      const obs = [], lim = it < 3 ? 7 : 3;// [paikka, suunta, poikkeama mm]
      // Väriltään tasaisen alueen reunat: puolikorkeus keskeltä ulospäin.
      const edge = (f, dir) => { const top = Math.max(f(0), f(dir), f(-dir)); if (top < .4) return null; let q = f(0); for (let t = .5; t <= 11; t += .5) { const z = f(dir * t); if (z < top / 2 && q >= top / 2) return t - .5 * (top / 2 - z) / (q - z); q = z } return null };
      for (let k = 0; k < 20; k++) {
        const s = k % 2 ? -1 : 1;
        for (const d of [-5, 0, 5]) for (const [r, e] of [[166, 4], [103, 4]]) {
          const a = k * 18 + d, o = edge(t => s * at(r + t, a), 1), i = edge(t => s * at(r + t, a), -1);
          if (o !== null && i !== null && Math.abs(o + i - 2 * e) < 5) obs.push([pol(r, a), pol(1, a), (o - i) / 2]);// renkaan keskiviiva
        }
        for (const r of [164, 166, 168, 101, 103, 105]) {// väri vaihtuu langan kohdalla
          const a = k * 18 + 9, f = t => s * at(r, a + t / r * 180 / Math.PI); let q = f(-8), hit = null;
          for (let t = -7.5; t <= 8; t += .5) { const z = f(t); if (q > 0 && z <= 0) { const x = t - .5 * -z / (q - z); if (hit === null || Math.abs(x) < Math.abs(hit)) hit = x } q = z }
          if (hit !== null && f(hit - 4) > .3 && f(hit + 4) < -.3) obs.push([pol(r, a), pol(1, a + 90), hit]);
        }
      }
      const ok = obs.filter(o => Math.abs(o[2]) < lim); if (ok.length < 60) return null;
      const M = Array.from({ length: 8 }, () => new Float64Array(9));
      for (const [p, n, e] of ok) { const J = MODES([p[0] / 170, p[1] / 170]).map(q => q[0] * n[0] + q[1] * n[1]); for (let a = 0; a < 8; a++) { for (let b = 0; b < 8; b++) M[a][b] += J[a] * J[b]; M[a][8] += J[a] * e } }
      for (let a = 0; a < 8; a++) M[a][a] += 1e-3;
      for (let c = 0; c < 8; c++) for (let i = 0; i < 8; i++) if (i !== c) { const f = M[i][c] / M[c][c]; for (let j = c; j < 9; j++) M[i][j] -= f * M[c][j] }
      const d = M.map((r, i) => r[8] / r[i]);
      c = REF.map(p => { let [x, y] = p; MODES([x / 170, y / 170]).forEach((q, i) => { x += d[i] * q[0]; y += d[i] * q[1] }); return H([x, y]) });
      if (Math.max(...d.map(Math.abs)) < .01) break;
    }
    return c;
  }
  // Tupla- ja triplarenkaan todelliset reunat [tripla sisä, ulko, tupla sisä, ulko], mm. Leveys vaihtelee tauluittain.
  const RINGS = [99, 107, 162, 170];
  function ringsOf({ data: D, width: w, height: h }, c) {
    const H = homography(REF, c), out = [[], [], [], []], at = (r, a, s) => {
      const p = H(pol(r, a)), X = p[0] - .5, Y = p[1] - .5, u = Math.floor(X), v = Math.floor(Y); if (u < 0 || v < 0 || u >= w - 1 || v >= h - 1) return 0;
      const f = X - u, g = Y - v, C = i => s > 0 ? D[i] - Math.max(D[i + 1], D[i + 2]) : D[i + 1] - Math.max(D[i], D[i + 2]), i = 4 * (v * w + u);
      return (1 - g) * ((1 - f) * C(i) + f * C(i + 4)) + g * ((1 - f) * C(i + 4 * w) + f * C(i + 4 * w + 4));
    };
    for (let k = 0; k < 20; k++) for (const d of [-5, -2, 2, 5]) [103, 166].forEach((r, j) => {
      const s = k % 2 ? -1 : 1, a = k * 18 + d, top = [-2, -1, 0, 1, 2].map(t => at(r + t, a, s)).sort((x, y) => x - y)[2]; if (top < 25) return;
      for (const e of [-1, 1]) { let q = at(r + e, a, s); for (let t = 1.5; t < 10; t += .5) { const z = at(r + e * t, a, s); if (z < top / 2 && q >= top / 2) { out[2 * j + (e > 0)].push(r + e * (t - .5 * (top / 2 - z) / (q - z))); break } q = z } }
    });
    if (out.some(o => o.length < 30)) return RINGS;
    const R = out.map(o => o.sort((x, y) => x - y)[o.length >> 1]);
    return R.every((v, i) => Math.abs(v - RINGS[i]) < 4) && R[1] - R[0] > 6.5 && R[3] - R[2] > 6.5 ? R.map(v => Math.round(v * 10) / 10) : RINGS;
  }
  // Palauttaa neljä kohdistuspistettä suhteellisina (0–1) koordinaatteina tai null. Olettaa, että 20 on ylhäällä.
  function findBoard(img) {
    if (!img) return null;
    const { data, width: W, height: h0 } = img, d = new Float32Array(W * h0);
    for (let i = 0, j = 0; j < d.length; i += 4, j++) {
      const r = data[i], g = data[i + 1], b = data[i + 2], q = Math.max(0, r - Math.max(g, b)) - Math.max(0, g - Math.max(r, b));
      d[j] = Math.max(-1, Math.min(1, q / 60));
    }
    const pyr = [{ w: W, h: h0, d }]; while (Math.min(pyr[0].w, pyr[0].h) > 200) pyr.unshift(shrink(pyr[0]));
    // Siirto, koko, venytys, kierto ja perspektiivi: kahdeksan tapaa liikuttaa kulmia.
    const u = REF.map(p => [p[0] / 170, p[1] / 170]);
    const modes = [u.map(() => [1, 0]), u.map(() => [0, 1]), u, u.map(p => [p[0], -p[1]]), u.map(p => [p[1], p[0]]), u.map(p => [-p[1], p[0]]), u.map(p => [p[0] * p[0], p[0] * p[1]]), u.map(p => [p[0] * p[1], p[1] * p[1]])];
    const climb = (m, b, from, to, M) => {
      b = { c: b.c, s: fit(m, b.c, 1, M) };
      for (let st = from; st >= to; st /= 2) for (let go = true, n = 0; go && n < 40; n++) {
        go = false;
        for (const q of modes) for (const k of [st, -st]) { const c = b.c.map((p, i) => [p[0] + k * q[i][0], p[1] + k * q[i][1]]), s = fit(m, c, 1, M); if (s > b.s + 1e-6) { b = { c, s }; go = true } }
      }
      return b;
    };
    const finish = b => {
      if (b.s < .4) return null;
      const { w, h } = pyr.at(-1), sure = b.s; b = climb(pyr.at(-1), b, 2, .1, FINE);
      if (b.s < .4) return null;
      const c = refine(pyr.at(-1), b.c) || b.c;
      return { pts: c.map(p => [p[0] / w, p[1] / h]), score: sure, rings: ringsOf(img, c) };
    };
    for (const l of pyr.slice(-2).reverse()) {
      let g = guess(l); if (!g) continue;
      g = climb(l, g, 4, .25); if (l !== pyr.at(-1)) g = climb(pyr.at(-1), { c: g.c.map(p => [p[0] * 2, p[1] * 2]) }, 2, .25);
      if (g.s > .75) return finish(g);
    }
    // Varalla hitaampi haku koko kuvasta.
    const m = pyr[0], S = Math.min(m.w, m.h), top = [];
    for (let R = S * .2; R < S * .56; R *= 1.07) for (let y = R * .8; y < m.h - R * .8; y += 3) for (let x = R * .8; x < m.w - R * .8; x += 3) for (const t of [-12, -6, 0, 6, 12]) {
      const c = ANG.map(a => { const p = pol(R, a + t); return [p[0] + x, p[1] + y] }), s = fit(m, c, 7);
      if (top.length < 12 || s > top[11].s) { top.push({ s, c }); top.sort((a, b) => b.s - a.s); top.length = Math.min(top.length, 12) }
    }
    let b = null;
    for (const t of top) { const r = climb(m, t, 6, .5); if (!b || r.s > b.s) b = r }
    for (const l of pyr.slice(1)) b = climb(l, { c: b.c.map(p => [p[0] * 2, p[1] * 2]) }, 3, .25);
    return finish(b);
  }

  // ----- Tikkojen tunnistus -----
  const N = 640, HALF = 256, MM = 2 * HALF / N, P = N * N;
  // Suoristaa kameran kuvan taulun tasoon (bilineaarinen näyte). Kuvan ulkopuoli jää mustaksi.
  const toPx = (cal, w, h) => homography(REF, cal.map(p => [p[0] * w, p[1] * h]));
  function warp(cal, img) {
    const { data: D, width: w, height: h } = img, H = toPx(cal, w, h), o = new Uint8Array(P * 3);// 0 = kuvan ulkopuolella, muuten vähintään 1
    for (let y = 0, j = 0; y < N; y++) for (let x = 0; x < N; x++, j += 3) {
      const p = H([(x + .5) * MM - HALF, (y + .5) * MM - HALF]), X = p[0] - .5, Y = p[1] - .5, u = Math.floor(X), v = Math.floor(Y);
      if (u < 0 || v < 0 || u >= w - 1 || v >= h - 1) continue;
      const a = X - u, b = Y - v, k = 4 * (v * w + u), l = k + 4 * w, q = (1 - a) * (1 - b), r = a * (1 - b), s = (1 - a) * b, t = a * b;
      for (let c = 0; c < 3; c++) o[j + c] = Math.max(1, q * D[k + c] + r * D[k + 4 + c] + s * D[l + c] + t * D[l + 4 + c] + .5);
    }
    return o;
  }
  // ----- Kohdistuksen seuranta: puhelimen pieni liike korjataan joka kuvassa vertaamalla tyhjän taulun kuvaan -----
  const MODES = ([x, y]) => [[1, 0], [0, 1], [x, y], [x, -y], [y, x], [-y, x], [x * x, x * y], [x * y, y * y]];
  function template(e) {
    const L = new Float32Array(P); for (let i = 0; i < P; i++) L[i] = .3 * e[3 * i] + .6 * e[3 * i + 1] + .1 * e[3 * i + 2];
    const level = (g, want) => {// g = näytepisteiden väli pikseleinä; keskiarvo 3x3 pisteestä
      const at = i => { let s = 0; for (let a = -1; a < 2; a++) for (let b = -1; b < 2; b++) s += L[i + g * (a * N + b)]; return s / 9 }, c = [];
      for (let y = 40; y < N - 40; y += 2) for (let x = 40; x < N - 40; x += 2) {
        const m = [(x + .5) * MM - HALF, (y + .5) * MM - HALF]; if (Math.hypot(...m) > 174) continue;
        const i = y * N + x, gx = (at(i + g) - at(i - g)) / (2 * g * MM), gy = (at(i + g * N) - at(i - g * N)) / (2 * g * MM), s = Math.hypot(gx, gy);
        if (s > 6 / g) c.push({ m, v: at(i), s, J: MODES([m[0] / 170, m[1] / 170]).map(q => gx * q[0] + gy * q[1]) });
      }
      const st = Math.max(1, c.length / want); return { g, p: Array.from({ length: Math.min(want, c.length) }, (_, k) => c[Math.floor(k * st)]) };
    };
    return [level(5, 2500), level(2, 3000), level(1, 4000)];
  }
  function track(T, cal, img) {
    const { data: D, width: w, height: h } = img; let fitOk = 0;
    for (const { g, p } of T) for (let it = 0; it < 5; it++) {
      const H = toPx(cal, w, h), R = [];
      for (const q of p) {
        let s = 0; for (let a = -1; a < 2; a++) for (let b = -1; b < 2; b++) {
          const z = H([q.m[0] + a * g * MM, q.m[1] + b * g * MM]), X = z[0] - .5, Y = z[1] - .5, u = Math.floor(X), v = Math.floor(Y); if (u < 0 || v < 0 || u >= w - 1 || v >= h - 1) continue;
          const c = X - u, d = Y - v, k = 4 * (v * w + u), l = k + 4 * w, Y0 = i => .3 * D[i] + .6 * D[i + 1] + .1 * D[i + 2];
          s += (1 - d) * ((1 - c) * Y0(k) + c * Y0(k + 4)) + d * ((1 - c) * Y0(l) + c * Y0(l + 4));
        }
        R.push(s / 9);
      }
      const rt = p.map((q, i) => q.v > 20 ? R[i] / q.v : 1).sort((a, b) => a - b), G = rt[rt.length >> 1] || 1;
      const M = Array.from({ length: 8 }, () => new Float64Array(9)); fitOk = 0;
      p.forEach((q, i) => {
        const e = R[i] / G - q.v, k = 1 / (1 + (e / 18) ** 2) ** 2; if (Math.abs(e) < 25) fitOk++;
        for (let a = 0; a < 8; a++) { const t = k * q.J[a]; for (let b = a; b < 8; b++) M[a][b] += t * q.J[b]; M[a][8] += t * e }
      });
      for (let a = 0; a < 8; a++) { for (let b = 0; b < a; b++) M[a][b] = M[b][a]; M[a][a] += 1e-3 + M[a][a] * 1e-4 }
      for (let c = 0; c < 8; c++) for (let i = 0; i < 8; i++) if (i !== c) { const f = M[i][c] / M[c][c]; for (let j = c; j < 9; j++) M[i][j] -= f * M[c][j] }
      const d = M.map((r, i) => r[8] / r[i]);
      cal = REF.map(p => { const m = MODES([p[0] / 170, p[1] / 170]); let x = p[0], y = p[1]; m.forEach((q, i) => { x -= d[i] * q[0]; y -= d[i] * q[1] }); const z = H([x, y]); return [z[0] / w, z[1] / h] });
      fitOk /= p.length;
      if (Math.max(...d.map(Math.abs)) < .03) break;
    }
    return cal.flat().every(v => v > -.5 && v < 1.5) ? { cal, fit: fitOk } : { cal: null, fit: 0 };
  }
  function half(img, max) {// pienennys taulun etsintää varten
    const k = Math.max(1, Math.round(Math.max(img.width, img.height) / max)); if (k === 1) return img;
    const w = Math.floor(img.width / k), h = Math.floor(img.height / k), o = new Uint8ClampedArray(w * h * 4);
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) for (let c = 0; c < 3; c++) { let s = 0; for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) s += img.data[4 * ((y * k + a) * img.width + x * k + b) + c]; o[4 * (y * w + x) + c] = s / k / k }
    return { data: o, width: w, height: h };
  }
  // Kameran automaattinen valotus muuttuu: tasataan kirkkaus mediaanisuhteella.
  function gains(a, b) {
    return [0, 1, 2].map(c => { const r = []; for (let i = c; i < a.length; i += 303) if (b[i] > 30 && a[i] > 10 && b[i] < 245) r.push(a[i] / b[i]); r.sort((x, y) => x - y); return r.length > 50 ? Math.min(1.6, Math.max(.6, r[r.length >> 1])) : 1 });
  }
  // Nopea arvio muuttuneesta alasta (mm²) 6 mm ruutujen keskiarvoista: kohina ja pieni tärinä eivät näy.
  const Q = 8, NB = N / Q;
  function blocks(a) {
    const o = new Float32Array(NB * NB * 3);
    for (let y = 1; y < N; y += 2) for (let x = 1; x < N; x += 2) { const i = 3 * (y * N + x), k = 3 * ((y / Q | 0) * NB + (x / Q | 0)); o[k] += a[i]; o[k + 1] += a[i + 1]; o[k + 2] += a[i + 2] }
    for (let i = 0; i < o.length; i++) o[i] /= Q * Q / 4;
    return o;
  }
  function moved(a, b) {
    const A = blocks(a), B = blocks(b), g = gains(a, b); let n = 0;
    for (let i = 0; i < A.length; i += 3) if (Math.max(Math.abs(A[i] - g[0] * B[i]), Math.abs(A[i + 1] - g[1] * B[i + 1]), Math.abs(A[i + 2] - g[2] * B[i + 2])) > 24) n++;
    return n * (Q * MM) ** 2;
  }
  // Muutoskartta, joka sietää pienen tärähdyksen: arvo saa löytyä vertailukuvan viereisistä pisteistä.
  function change(a, b) {
    const g = gains(a, b), o = new Uint8Array(P);
    for (let y = 2; y < N - 2; y++) for (let x = 2; x < N - 2; x++) {
      const i = y * N + x; let m = 0; if (!a[3 * i] || !b[3 * i] || !b[3 * (i - 2)] || !b[3 * (i + 2)] || !b[3 * (i - 2 * N)] || !b[3 * (i + 2 * N)]) continue;
      for (let c = 0; c < 3; c++) {
        const v = a[3 * i + c]; if (Math.abs(v - g[c] * b[3 * i + c]) <= m) continue;
        let lo = 255, hi = 0; for (let k = -1; k < 2; k++) for (let l = -1; l < 2; l++) { const q = b[3 * (i + k * N + l) + c]; if (q < lo) lo = q; if (q > hi) hi = q }
        m = Math.max(m, v - g[c] * hi, g[c] * lo - v);
      }
      o[i] = Math.min(255, m);
    }
    return o;
  }
  function blobs(d) {
    const seen = new Uint8Array(P), out = [];
    for (let s = 0; s < P; s++) if (d[s] > 38 && !seen[s]) {
      const q = [s]; seen[s] = 1;
      for (let k = 0; k < q.length; k++) { const i = q[k], x = i % N; if (x < 2 || x > N - 3 || i < 2 * N || i >= P - 2 * N) continue; for (let a = -2; a < 3; a++) for (let b = -2; b < 3; b++) { const j = i + a * N + b; if (!seen[j] && d[j] > 18) { seen[j] = 1; q.push(j) } } }
      if (q.length >= 14) out.push(q);
    }
    return out.sort((a, b) => b.length - a.length);
  }
  const mm = i => [(i % N + .5) * MM - HALF, (Math.floor(i / N) + .5) * MM - HALF];
  // Ohut teräskärki erottuu mustasta heikosti: seurataan runkoa jatkavaa viivaa, jolla kuva on muuttunut.
  function needle(cur, ref, from, dir, side) {
    const g = gains(cur, ref), diff = (x, y) => {
      const X = (x + HALF) / MM - .5, Y = (y + HALF) / MM - .5, u = Math.floor(X), v = Math.floor(Y); if (u < 1 || v < 1 || u > N - 3 || v > N - 3) return 0;
      const a = X - u, b = Y - v, D = i => (cur[3 * i] - g[0] * ref[3 * i]) * .33 + (cur[3 * i + 1] - g[1] * ref[3 * i + 1]) * .34 + (cur[3 * i + 2] - g[2] * ref[3 * i + 2]) * .33, i = v * N + u;
      return (1 - b) * ((1 - a) * D(i) + a * D(i + 1)) + b * ((1 - a) * D(i + N) + a * D(i + N + 1));
    };
    const best = [null, null];// tumma viiva, kirkas viiva
    for (let w = -side; w <= side; w += .5) for (let k = -24; k <= 24; k += 4) {
      const c = Math.cos(k * Math.PI / 180), s = Math.sin(k * Math.PI / 180), dx = dir[0] * c - dir[1] * s, dy = dir[0] * s + dir[1] * c, x = from[0] - dir[1] * w, y = from[1] + dir[0] * w, v = [];
      for (let t = 0; t <= 16; t += .5) v.push(diff(x + dx * t, y + dy * t));
      let sum = 0, end = -1, sign = 0, miss = 0, n = 1;
      for (let i = 1; i < v.length - 1; i++) {
        const m = (v[i - 1] + v[i] + v[i + 1]) / 3, on = Math.abs(m) > Math.max(14, i > 3 ? .5 * sum / n : 0) && (!sign || m * sign > 0);
        if (on) { sum += Math.min(Math.abs(m), 90) - 8; n++; end = i; miss = 0; if (!sign && i > 2) sign = Math.sign(m) } else if (++miss > 1) break;
      }
      sum -= Math.abs(k) * .4 + Math.abs(w) * 4;
      const q = sign < 0 ? 0 : 1; if (end >= 3 && (!best[q] || sum > best[q].sum)) best[q] = { sum, len: end * .5, tip: [x + dx * end * .5, y + dy * end * .5] };
    }
    // Tikan varjo kulkee kärjen vieressä tummana: selvä kirkas viiva on silloin itse kärki.
    const [dark, bright] = best;
    return !dark || (bright && bright.len >= 3 && bright.sum > .4 * dark.sum) ? bright : dark;
  }
  // Kohina kärjen edessä venyttää tikkaa: etsitään kohta, jossa teräskärki oikeasti päättyy.
  function settle(cur, ref, tip, dir) {
    const g = gains(cur, ref), diff = (x, y) => {
      const X = (x + HALF) / MM - .5, Y = (y + HALF) / MM - .5, u = Math.floor(X), v = Math.floor(Y); if (u < 1 || v < 1 || u > N - 3 || v > N - 3) return 0;
      const a = X - u, b = Y - v, D = i => (cur[3 * i] - g[0] * ref[3 * i] + cur[3 * i + 1] - g[1] * ref[3 * i + 1] + cur[3 * i + 2] - g[2] * ref[3 * i + 2]) / 3, i = v * N + u;
      return (1 - b) * ((1 - a) * D(i) + a * D(i + 1)) + b * ((1 - a) * D(i + N) + a * D(i + N + 1));
    };
    let best = null;
    for (let w = -2.5; w <= 2.5; w += .5) for (let k = -16; k <= 16; k += 4) {
      const c = Math.cos(k * Math.PI / 180), s = Math.sin(k * Math.PI / 180), dx = dir[0] * c - dir[1] * s, dy = dir[0] * s + dir[1] * c, x = tip[0] - dir[1] * w - dir[0] * 8, y = tip[1] + dir[0] * w - dir[1] * 8, v = [];
      for (let t = 0; t <= 10; t += .5) v.push((diff(x + dx * t - dy * .5, y + dy * t + dx * .5) + diff(x + dx * t + dy * .5, y + dy * t - dx * .5)) / 2);
      let sum = 0; for (let i = 2; i < 14; i++) sum += v[i];
      const q = Math.abs(sum) - Math.abs(k) * 1.5 - Math.abs(w) * 12; if (!best || q > best.q) best = { q, v, x, y, dx, dy, sign: Math.sign(sum) };
    }
    const v = best.v.map(q => q * best.sign), mid = v.slice(2, 12).sort((a, b) => a - b)[5]; if (mid < 14) return tip;
    let i = v.length - 1; while (i > 4 && v[i] < mid / 2) i--;
    if (i === 4 || i === v.length - 1) return tip;
    const t = (i + (v[i] - mid / 2) / Math.max(1, v[i] - v[i + 1])) * .5;
    return [best.x + best.dx * t, best.y + best.dy * t];
  }
  const STEEL = 0;// teräskärkeä näkyvissä, mm: opitaan tikoista
  const SUNK = 2.5;// rungon pään etureunasta sen keskelle, mm
  // Tikan rungon etupää: from on arvioitu kärki, dir suunta kärkeen päin. Palauttaa null, jos runkoa ei erotu.
  function barrel(cur, ref, from, dir) {
    const g = gains(cur, ref), D = (x, y) => {
      const u = Math.round((x + HALF) / MM - .5), v = Math.round((y + HALF) / MM - .5); if (u < 1 || v < 1 || u > N - 2 || v > N - 2) return 0;
      const i = 3 * (v * N + u); return Math.max(Math.abs(cur[i] - g[0] * ref[i]), Math.abs(cur[i + 1] - g[1] * ref[i + 1]), Math.abs(cur[i + 2] - g[2] * ref[i + 2]));
    };
    let o = from, d = dir, edge = null, thin = 0;
    for (let it = 0; it < 3; it++) {
      const at = (t, w) => D(o[0] - d[0] * t - d[1] * w, o[1] - d[1] * t + d[0] * w);// t = taaksepäin kärjestä
      const P0 = []; for (let t = -5; t <= 26; t += .5) { let q = 0; for (let w = -2; w <= 2; w += .5) q += Math.min(120, at(t, w)); P0.push(q / 9) }
      const lev = P0.slice(24, 52).sort((a, b) => a - b)[14]; if (lev < 20) return null;
      let k = P0.findIndex((q, i) => i + 3 < P0.length && [0, 1, 2, 3].every(z => P0[i + z] > lev / 2)); if (k < 0) return null;
      edge = -5 + .5 * k - (k ? .5 * (P0[k] - lev / 2) / Math.max(1, P0[k] - P0[k - 1]) : 0);
      // Runko voi jatkua kentälle, josta se erottuu heikommin.
      let e = k; while (e > 0 && P0[e - 1] > 42) e--; if (k - e >= 4) edge = -5 + .5 * e;
      const mid = [];// reunojen puoliväli rungon matkalla
      for (let t = edge + 2.5; t <= edge + 16; t += .5) {
        const c = [0, .5, -.5, 1, -1].find(w => at(t, w) > lev * .4); if (c === undefined) continue;
        let a = c, b = c; while (a > -7 && (at(t, a - .4) > lev * .4 || at(t, a - .8) > lev * .4)) a -= .4; while (b < 7 && (at(t, b + .4) > lev * .4 || at(t, b + .8) > lev * .4)) b += .4;
        if (b - a > 3.5 && b - a < 10) mid.push([t, (a + b) / 2]);
      }
      if (mid.length < 8) return null;
      // Mediaanisuora kestää yksittäiset virheelliset viipaleet.
      const sl = []; for (let a = 0; a < mid.length; a++) for (let b = a + 6; b < mid.length; b++) sl.push((mid[b][1] - mid[a][1]) / (mid[b][0] - mid[a][0])); if (!sl.length) return null;
      const md = a => a.sort((x, y) => x - y)[a.length >> 1], m = Math.max(-.4, Math.min(.4, md(sl))), c = md(mid.map(([t, w]) => w - m * t)), w = c + m * edge;
      const n = Math.hypot(1, m), nd = [(d[0] + d[1] * m) / n, (d[1] - d[0] * m) / n];
      o = [o[0] - d[0] * edge - d[1] * w, o[1] - d[1] * edge + d[0] * w]; d = nd;
    }
    {// leveys heti etureunan takana
      const at = (t, w) => D(o[0] - d[0] * t - d[1] * w, o[1] - d[1] * t + d[0] * w), lv = []; for (let t = 1; t < 14; t += .5) lv.push(Math.max(at(t, 0), at(t, .8), at(t, -.8)));
      const lim = Math.max(24, .4 * lv.sort((a, b) => a - b)[lv.length >> 1]), width = t => { let n = 0; for (let w = -5; w <= 5; w += .5) if (at(t, w) > lim) n++; return n * .5 };
      while (thin < 14 && !(width(thin) + width(thin + .5) + width(thin + 1) + width(thin + 1.5) >= 18)) thin += .5;
    }
    const L = (x, y) => { const u = Math.round((x + HALF) / MM - .5), v = Math.round((y + HALF) / MM - .5); if (u < 1 || v < 1 || u > N - 2 || v > N - 2) return 0; let z = 0; for (let a = -1; a < 2; a++) for (let b = -1; b < 2; b++) { const i = 3 * ((v + a) * N + u + b), r = ref[i], q = ref[i + 1], e = ref[i + 2]; z += Math.max(.3 * r + .6 * q + .1 * e, 1.5 * (Math.max(r, q, e) - Math.min(r, q, e))) } return z / 9 };
    return {
      edge: o, dir: d, thin, light: L(o[0] + d[0] * 2, o[1] + d[1] * 2) > 150,// vaaleaa tai värillistä taulua vasten teräskärki erottuisi
steel: p => { const v = []; for (let k = 1; k <= 8; k++) { const t = k / 9, x = o[0] + (p[0] - o[0]) * t, y = o[1] + (p[1] - o[1]) * t, q = w => D(x - d[1] * w, y + d[0] * w); v.push(Math.max(q(0), q(.8), q(-.8)) - Math.max(q(3), q(-3))) } return v.sort((a, b) => a - b)[3] },// erottuuko kärki ympäristöstään
    };
  }
  // Tikan takaosa: rungon takapää (vaalea runko vaihtuu tummaksi varreksi) ja sulan pää, mm rungon etureunasta taaksepäin.
  function back(cur, px, nose) {
    const { edge: o, dir: d } = nose, lum = t => { let s = 0; for (let w = -1; w <= 1; w++) { const x = Math.floor((o[0] - d[0] * t - d[1] * w + HALF) / MM), y = Math.floor((o[1] - d[1] * t + d[0] * w + HALF) / MM); if (x < 0 || y < 0 || x >= N || y >= N) return -1; const i = 3 * (y * N + x); s += cur[i] + cur[i + 1] + cur[i + 2] } return s / 9 };
    const L = []; for (let t = 0; t < 62; t += .5) L.push(lum(t));
    let rear = null; for (let i = 6; i < L.length - 8 && rear === null; i++) { const b = L.slice(1, Math.min(i, 24)).sort((x, y) => x - y), m = b[b.length >> 1]; if ([0, 1, 2, 3, 4].every(k => L[i + k] >= 0 && L[i + k] < .68 * m)) rear = i / 2 }
    const q = []; for (const i of px) { const [x, y] = mm(i), a = o[0] - x, b = o[1] - y, t = a * d[0] + b * d[1]; if (Math.abs(a * d[1] - b * d[0]) < 16) q.push(t) }
    q.sort((x, y) => x - y); return rear === null || q.length < 50 ? null : { rear, tail: q[Math.floor(q.length * .995)] };
  }
  // Uuden tikan kärki. Palauttaa null, jos muutosta ei ole, tai {ok:false}, jos kärkeä ei voi päätellä.
  function findDart(cur, ref, steel = STEEL, aim = null) {// aim = aiempien tikkojen suunta
    const B = blobs(change(cur, ref)); if (!B.length) return null;
    const box = q => { let a = N, b = 0, c = N, d = 0; for (const i of q) { const x = i % N, y = i / N | 0; a = Math.min(a, x); b = Math.max(b, x); c = Math.min(c, y); d = Math.max(d, y) } return [a, b, c, d] };
    // Musta varsi mustalla taululla jää näkymättä: sulka, runko ja kärki kootaan samaksi tikaksi.
    let px = B[0], bb = box(px); const rest = B.slice(1).map(q => [q, box(q)]);
    for (let again = true; again;) { again = false; for (let k = 0; k < rest.length; k++) { const [q, c] = rest[k], gx = Math.max(c[0] - bb[1], bb[0] - c[1], 0), gy = Math.max(c[2] - bb[3], bb[2] - c[3], 0); if (Math.hypot(gx, gy) * MM < (q.length * MM * MM > 40 ? 38 : 9)) { px = px.concat(q); bb = box(px); rest.splice(k--, 1); again = true } } }
    const area = px.length * MM * MM; if (area < 90) return null;
    const pts = px.map(mm); let mx = 0, my = 0; for (const p of pts) { mx += p[0]; my += p[1] } mx /= pts.length; my /= pts.length;
    let xx = 0, xy = 0, yy = 0; for (const p of pts) { const a = p[0] - mx, b = p[1] - my; xx += a * a; xy += a * b; yy += b * b }
    const th = Math.atan2(2 * xy, xx - yy) / 2; let ux = Math.cos(th), uy = Math.sin(th);
    const profile = () => {// viipaleet akselia pitkin, 2 mm välein
      let t0 = 1e9, t1 = -1e9; for (const p of pts) { const t = (p[0] - mx) * ux + (p[1] - my) * uy; if (t < t0) t0 = t; if (t > t1) t1 = t }
      const bins = Array.from({ length: Math.floor((t1 - t0) / 2) + 1 }, () => ({ n: 0, lo: 1e9, hi: -1e9, s: 0 }));
      for (const p of pts) { const a = p[0] - mx, b = p[1] - my, t = a * ux + b * uy, v = b * ux - a * uy, q = bins[Math.floor((t - t0) / 2)]; q.n++; q.s += v; q.lo = Math.min(q.lo, v); q.hi = Math.max(q.hi, v) }
      return { t0, t1, bins, len: t1 - t0 };
    };
    let f = profile(); const wide = b => b.n ? b.hi - b.lo + MM : 0, mean = a => a.reduce((x, b) => x + wide(b), 0) / a.length;
    const k = Math.max(1, Math.round(f.bins.length * .35)), A = mean(f.bins.slice(0, k)), Z = mean(f.bins.slice(-k));
    // Kuvan reunaan katkeava pää on aina sulan puoli. Muuten kapea pää = kärki, alkupäässä.
    const cut = (t, s) => { for (let q = 0; q <= 7; q += .8) for (let w = -4; w <= 4; w += .8) { const x = Math.floor((mx + ux * (t + s * q) - uy * w + HALF) / MM), y = Math.floor((my + uy * (t + s * q) + ux * w + HALF) / MM); if (x < 3 || y < 3 || x > N - 4 || y > N - 4 || !cur[3 * (y * N + x)]) return true } return false };
    const c0 = cut(f.t0, -1), c1 = cut(f.t1, 1);
    const al = aim ? -(ux * aim[0] + uy * aim[1]) : 0;// kamera näkee kaikki tikat suunnilleen samaan suuntaan kallellaan
    if (Math.abs(al) > .35 ? al < 0 : c0 !== c1 ? c0 : Z < A) { ux = -ux; uy = -uy; f = profile() }
    const W = Math.max(...f.bins.map(wide)), ratio = Math.min(A, Z) / Math.max(A, Z);
    // Suora sovitetaan kapeaan osaan (kärki ja runko), jotta sulka ei vedä sitä vinoon.
    const thin = []; for (let i = 0; i < f.bins.length; i++) { const b = f.bins[i]; if (b.n && wide(b) > Math.max(12, W * .6)) break; if (b.n) thin.push([f.t0 + 2 * i + 1, b.s / b.n, b.n]) }
    let v = thin.length ? thin[0][1] : 0;
    if (thin.length > 5) { let n = 0, a = 0, b = 0, c = 0, e = 0; for (const [t, s, w] of thin) { n += w; a += w * t; b += w * s; c += w * t * t; e += w * t * s } const sl = (n * e - a * b) / (n * c - a * a); v = (b - sl * a) / n + sl * f.t0 }
    const t = f.t0 + .6, tip = [mx + ux * t - uy * v, my + uy * t + ux * v];
    let seen = 0; while (seen < f.bins.length && wide(f.bins[seen]) < 4.2) seen++;// kärki erottuu jo rungon edessä
    const nd = needle(cur, ref, tip, [-ux, -uy], seen > 1 ? 1 : 3); if (nd) { tip[0] = nd.tip[0]; tip[1] = nd.tip[1] }
    [tip[0], tip[1]] = settle(cur, ref, tip, [-ux, -uy]);
    // Rungon etupää. Keskiviiva sovitetaan rungon reunojen puoliväliin ja pää haetaan siitä, missä leveä muutos alkaa.
    const nose = barrel(cur, ref, tip, [-ux, -uy]); let guess = false, shown = null;
    if (nose) {
      const { edge, dir, light, thin } = nose; shown = (tip[0] - edge[0]) * dir[0] + (tip[1] - edge[1]) * dir[1];
      // Kapea pää on teräskärki (thin = sen pituus). Muuten kärjen pitää erottua rungon edessä ohuena viivana.
      if (thin > 3.5) shown = Math.max(0, shown) + thin;
      else if (shown < 1.5 || nose.steel(tip) < 45) {
        // Teräskärkeä ei näy: runko on taulussa kiinni ja osumakohta sen pään keskellä, ei etureunassa. Suippo pää = kärkeä pilkistää esiin.
        shown = 0; const q = !light && steel > 3 ? steel : -Math.max(0, SUNK - 1.5 * thin); guess = q > 0; tip[0] = edge[0] + dir[0] * q; tip[1] = edge[1] + dir[1] * q;
      }
    }
    const tailEnd = nose && back(cur, px, nose);
    const ok = f.len > 22 && f.len > 1.25 * W && ratio < .72 && thin.length >= 4, firm = f.len > 22 && !!nose;
    return { ok, firm, guess, shown, nose, back: tailEnd, tip, area, px, len: f.len, wide: W, ratio, dir: [-ux, -uy], needle: nd ? nd.len : 0 };
  }

  // Onko tunnistettu tikka yhä paikallaan: muistuttavatko sen pisteet enemmän tikkaa vai tyhjää taulua.
  function stays(m, c, empty) {
    const a = gains(c, m.img), b = gains(c, empty); let n = 0;
    for (const i of m.px) { let d = 0, e = 0; for (let k = 3 * i; k < 3 * i + 3; k++) { d += Math.abs(c[k] - a[k % 3] * m.img[k]); e += Math.abs(c[k] - b[k % 3] * empty[k]) } if (d < e) n++ }
    return n > m.px.length * .35;
  }

  // Seuraa kuvavirtaa. feed(kuva) palauttaa tapahtuman tai null: {type:'dart', ok, tip}, {type:'clear'}.
  const HAND = 13000, GONE = 6;
  class Watcher {
    constructor(cal) { this.cal = cal; this.reset() }
    reset() { this.empty = this.ref = this.prev = this.T = null; this.still = this.lost = this.darts = 0; this.hand = false; this.marks = []; this.goneAt = 0; this.state = 'init'; this.steel = this.steel || []; this.aims = [] }
    setEmpty(c) { this.empty = this.ref = c; this.T = template(c); this.marks = []; this.goneAt = 0 }
    // Onko taulu tyhjä? Reiät, varjot ja valon muutos eivät estä, kun tunnistetut tikat ovat poissa ja kuva pysyy paikallaan.
    cleared(c, now) {
      const n = findDart(c, this.empty); if (!n) return true;
      if (this.marks.some(m => stays(m, c, this.empty))) { this.goneAt = 0; return false }
      this.goneAt = this.goneAt || now; this.hand = true;
      if ((n.ok || n.firm) && n.len > 45 && n.len < 200 && n.wide < 60 && n.area > 300 && n.area < 4000) return false;// taulussa on vielä jokin tikka
      const left = moved(c, this.empty); return now - this.goneAt >= (left < 600 ? 400 : left < HAND ? 2500 : 6000);
    }
    feed(img, now = Date.now()) {
      if (this.T) {
        const r = track(this.T, this.cal, img); this.fit = r.fit;
        if (r.fit > .6) { this.cal = r.cal; this.lost = 0 }
        else if (++this.lost % 8 === 7) {// puhelin siirtyi: etsitään taulu uudelleen
          const b = findBoard(half(img, 960)), q = b && b.score > .7 ? track(this.T, b.pts, img) : null;
          if (q && q.fit > .6) { this.cal = q.cal; this.lost = 0 }
          else if (b && b.score > .7 && this.lost > 14 && !this.darts) { this.cal = b.pts; this.reset(); return null }// kuvakulma vaihtui: aloitetaan alusta
          else if (b && b.score > .7 && this.lost > 14) { const e = warp(b.pts, img); if (!this.marks.some(m => stays(m, e, this.empty))) { this.cal = b.pts; this.reset(); return { type: 'clear', had: true } } }// puhelin siirtyi tikkoja haettaessa
        }
      }
      const c = warp(this.cal, img), p = this.prev; this.prev = c;
      if (!p) return null;
      if (moved(c, p) > 100) { this.still = this.goneAt = 0; if (this.ref && moved(c, this.ref) > HAND) this.hand = true; if (this.ref) this.state = this.hand ? 'hand' : 'move'; return null }
      if (++this.still < 2 || (this.still > 5 && this.still % (this.hand ? 3 : 8))) return null;// paikallaan olevaa kuvaa ei tutkita turhaan
      if (!this.ref) { this.setEmpty(c); this.state = 'ready'; return null }
      // Palasiko taulu tyhjäksi?
      if (!this.lost && (this.darts || this.hand) && this.cleared(c, now)) { const had = this.darts > 0; this.setEmpty(c); this.darts = 0; this.hand = false; this.state = 'ready'; return { type: 'clear', had } }
      if (this.lost || moved(c, this.ref) > HAND) { this.hand = true; this.state = 'hand'; return null }
      let aim = null; if (this.aims.length) { const x = this.aims.reduce((q, a) => q + a[0], 0), y = this.aims.reduce((q, a) => q + a[1], 0), l = Math.hypot(x, y); if (l > .6 * this.aims.length) aim = [x / l, y / l] }
      const n = findDart(c, this.ref, this.steel.length > 3 ? [...this.steel].sort((a, b) => a - b)[this.steel.length >> 1] : STEEL, aim);
      if (!n) { this.ref = c; this.hand = false; this.state = 'ready'; return null }
      if (this.hand) return null;// osa tikoista haettu: odotetaan, että taulu on tyhjä
      // Poistettu tikka paljastaa tyhjän taulun; uusi tikka ei.
      if (this.darts) { const e = change(c, this.empty); let g = 0; for (const i of n.px) if (e[i] < 18) g++; if (g > n.px.length * .6) { this.hand = true; this.state = 'hand'; return null } }
      // Aiempi tikka kärjen edessä: paikka on arvio.
      let hidden = false, over = 0;// over = kuinka suuri osa tikasta osuu aiempien päälle
      if (this.darts) { const e = change(this.ref, this.empty); for (const i of n.px) if (e[i] > 25) over += 1 / n.px.length; const o = n.nose ? n.nose.edge : n.tip, v = n.nose ? n.nose.dir : n.dir; let k = 0; for (let t = 0; t <= 6; t++) for (let w = -6; w <= 6; w++) { const x = Math.floor((o[0] + v[0] * t - v[1] * w + HALF) / MM), y = Math.floor((o[1] + v[1] * t + v[0] * w + HALF) / MM); if (x > 0 && y > 0 && x < N && y < N && e[y * N + x] > 25) k++ } hidden = k > 12;
        // Rungon näkyvä osa on liian lyhyt takaosaan nähden: loput on toisen tikan takana. Mitat on sovitettu oikeista tikoista.
        const b = n.back, gone = b ? (b.tail - b.rear - 20) / 1.14 - b.rear : 0;
        if (!n.shown && gone > GONE && gone < 45 && (hidden || k > 3)) { hidden = true; const q = n.nose; n.tip = [q.edge[0] + q.dir[0] * (gone - 1), q.edge[1] + q.dir[1] * (gone - 1)] }
      }
      if (n.firm && over < .05) n.ok = true;// selvä runko riittää, vaikka sulka peittäisi muun
      if (this.darts) {// tiivis ryhmä: melkein kokonaan näkyvä tikka lasketaan arviona, pelkkää sulkaa tai vartta ei
        const most = n.nose ? n.len > 65 && n.area > 500 : n.len > 85 && n.area > 600;
        if (!most && (!n.nose || n.len < 45)) n.ok = false; else if (most && (!n.ok || !n.nose)) n.ok = hidden = true;
      }
      if (n.ok && !hidden && n.nose) { this.aims.push(n.dir); if (this.aims.length > 9) this.aims.shift() }
      if (n.ok && !hidden && !n.guess && n.shown !== null && (n.shown || n.nose.light)) { this.steel.push(Math.min(10, Math.max(0, n.shown))); if (this.steel.length > 15) this.steel.shift() }
      { const e = change(c, this.empty), q = n.px.filter(i => e[i] > 25); this.marks.push({ img: c, px: q.length > 60 ? q : n.px }) }
      this.ref = c; this.darts++; this.state = 'ready';
      return { type: 'dart', ok: n.ok, hidden, guess: n.guess, dir: n.dir, tip: n.tip, over, info: n };
    }
  }
  return { ANG, REF, RINGS, pol, homography, findBoard, findDart, half, warp, template, track, moved, change, Watcher };
})();
if (typeof module !== 'undefined') module.exports = Eye;

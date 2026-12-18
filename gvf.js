/* Gradually varied flow in prismatic rectangular / trapezoidal channels (SI: m, m3/s).
   dy/dx = (S0 - Sf) / (1 - Fr^2), Sf from Manning. x is positive downstream. */
(function (root) {
  const G = 9.81;
  function geom(ch, y) { const b = ch.b, z = ch.z || 0; const A = (b + z * y) * y, P = b + 2 * y * Math.sqrt(1 + z * z), T = b + 2 * z * y; return { A, P, T, R: A / P, D: A / T, Ay: b * y * y / 2 + z * y * y * y / 3 }; }
  function check(ch, Q) {
    if (!(ch.b >= 0 && (ch.z || 0) >= 0 && (ch.b > 0 || ch.z > 0))) throw new Error('Give a positive bottom width or side slope');
    if (!(ch.n > 0)) throw new Error('Manning n must be positive'); if (!(Q > 0)) throw new Error('Discharge must be positive');
    if (!isFinite(ch.S0)) throw new Error('Bed slope is missing');
  }
  const Sf = (ch, Q, y) => { const g = geom(ch, y); return ch.n * ch.n * Q * Q / (g.A * g.A * Math.pow(g.R, 4 / 3)); };
  const Fr2 = (ch, Q, y) => { const g = geom(ch, y); return Q * Q * g.T / (G * g.A ** 3); };
  const E = (ch, Q, y) => { const A = geom(ch, y).A; return y + Q * Q / (2 * G * A * A); };
  const dydx = (ch, Q, y) => (ch.S0 - Sf(ch, Q, y)) / (1 - Fr2(ch, Q, y));
  function bisect(f, lo, hi) { let flo = f(lo); for (let i = 0; i < 200; i++) { const m = (lo + hi) / 2, fm = f(m); if ((fm > 0) === (flo > 0)) { lo = m; flo = fm; } else hi = m; } return (lo + hi) / 2; }
  function bracketUp(f, lo) { let hi = Math.max(1, 2 * lo); while (f(hi) > 0) { hi *= 2; if (hi > 1e5) throw new Error('No solution'); } return hi; }
  function criticalDepth(ch, Q) { check(ch, Q); const f = y => Fr2(ch, Q, y) - 1; return bisect(f, 1e-9, bracketUp(f, 1e-9)); }
  function normalDepth(ch, Q) { check(ch, Q); if (!(ch.S0 > 0)) return null; const f = y => Sf(ch, Q, y) - ch.S0; return bisect(f, 1e-9, bracketUp(f, 1e-9)); }
  function slopeType(ch, Q) {
    const yc = criticalDepth(ch, Q); if (ch.S0 === 0) return { type: 'H', yc, yn: null }; if (ch.S0 < 0) return { type: 'A', yc, yn: null };
    const yn = normalDepth(ch, Q); const type = Math.abs(yn - yc) <= 1e-6 * yc ? 'C' : yn > yc ? 'M' : 'S'; return { type, yc, yn };
  }
  // Profile name (M1, M2, M3, S1, S2, S3, C1, C3, H2, H3, A2, A3) for a depth y.
  function classify(ch, Q, y) {
    const st = slopeType(ch, Q), { yc, yn } = st, hi = yn === null ? yc : Math.max(yn, yc), lo = yn === null ? yc : Math.min(yn, yc);
    let zone = y > hi ? 1 : y > lo ? 2 : 3;
    if (st.type === 'C') zone = y > yc ? 1 : 3;
    if ((st.type === 'H' || st.type === 'A') && zone === 1) zone = 2;
    const trend = { M: { 1: 'rises in the flow direction (backwater)', 2: 'falls toward critical depth (drawdown)', 3: 'rises toward critical depth, ends in a jump' }, S: { 1: 'rises downstream, starts with a jump', 2: 'falls toward normal depth', 3: 'rises toward normal depth' } }[st.type];
    return { ...st, zone, name: st.type + zone, note: trend ? trend[zone] : '' };
  }
  // Direct step method: from control depth y1 to y2 in N equal depth steps. Returns stations with x (m, + downstream).
  function directStep(ch, Q, y1, y2, N) {
    check(ch, Q); N = N || 50; const out = []; let x = 0;
    const st = (y) => { const g = geom(ch, y); return { y, A: g.A, V: Q / g.A, E: E(ch, Q, y), Sf: Sf(ch, Q, y), Fr: Math.sqrt(Fr2(ch, Q, y)) }; };
    let p = st(y1); out.push({ x, ...p });
    for (let i = 1; i <= N; i++) {
      const q = st(y1 + (y2 - y1) * i / N), den = ch.S0 - (p.Sf + q.Sf) / 2;
      if (Math.abs(den) < 1e-15) throw new Error('Step reaches normal depth: choose a target depth a little away from yn');
      x += (q.E - p.E) / den; out.push({ x, ...q }); p = q;
    }
    return out;
  }
  // Integrate dy/dx with classical RK4 over a distance L (negative L = march upstream).
  function rk4(ch, Q, y0, L, N) {
    N = N || 400; const h = L / N, yc = criticalDepth(ch, Q), out = [{ x: 0, y: y0 }]; let y = y0;
    for (let i = 1; i <= N; i++) {
      const k1 = dydx(ch, Q, y), k2 = dydx(ch, Q, y + h * k1 / 2), k3 = dydx(ch, Q, y + h * k2 / 2), k4 = dydx(ch, Q, y + h * k3);
      const yn = y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6; if (!isFinite(yn) || (yn - yc) * (y - yc) <= 0) break; y = yn; out.push({ x: i * h, y });
    }
    return out;
  }
  // Momentum function and sequent depth of a hydraulic jump.
  const momentum = (ch, Q, y) => { const g = geom(ch, y); return Q * Q / (G * g.A) + g.Ay; };
  function sequentDepth(ch, Q, y) {
    const yc = criticalDepth(ch, Q), M = momentum(ch, Q, y), f = t => momentum(ch, Q, t) - M;
    if (Math.abs(y - yc) < 1e-9) return yc;
    return y < yc ? bisect(f, yc, bracketUp(t => -f(t), yc)) : bisect(f, 1e-9, yc);
  }
  function jump(ch, Q, y1) {
    const y2 = sequentDepth(ch, Q, y1), lo = Math.min(y1, y2), hi = Math.max(y1, y2);
    return { y1: lo, y2: hi, Fr1: Math.sqrt(Fr2(ch, Q, lo)), dE: E(ch, Q, lo) - E(ch, Q, hi), lengthApprox: 6 * hi };
  }
  // Sluice gate on a mild slope with uniform flow downstream: M3 curve from the vena contracta until the jump.
  function jumpBelowGate(ch, Q, yGate, N) {
    const st = slopeType(ch, Q); if (st.type !== 'M') throw new Error('This case needs a mild slope (yn > yc)');
    if (!(yGate > 0 && yGate < st.yc)) throw new Error('Depth at the gate must be below critical depth');
    const y1Star = sequentDepth(ch, Q, st.yn); // supercritical depth whose sequent is yn
    if (yGate >= y1Star) return { ...st, y1Star, drowned: true, x: 0, profile: [] };
    const prof = directStep(ch, Q, yGate, y1Star, N || 100);
    return { ...st, y1Star, drowned: false, x: prof[prof.length - 1].x, profile: prof, jump: jump(ch, Q, y1Star) };
  }
  const api = { G, geom, Sf, Fr2, E, dydx, criticalDepth, normalDepth, slopeType, classify, directStep, rk4, momentum, sequentDepth, jump, jumpBelowGate };
  if (typeof module !== 'undefined') module.exports = api; else root.GVF = api;
})(typeof window !== 'undefined' ? window : globalThis);

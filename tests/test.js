// Run: node tests/test.js — checks against closed-form results and hand calculations.
const assert = require('assert'); const V = require('../gvf.js'); const g = 9.81;
const near = (a, b, tol = 1e-6) => assert.ok(Math.abs(a - b) <= tol * Math.max(1, Math.abs(b)), a + ' vs ' + b);
const ch = { b: 5, z: 0, n: 0.015, S0: 0.0005 }, Q = 20, q = Q / 5;

// Critical depth, rectangular: yc = (q^2/g)^(1/3); Froude = 1 there
const yc = Math.cbrt(q * q / g); near(V.criticalDepth(ch, Q), yc, 1e-9); near(yc, 1.1771, 1e-4); near(V.Fr2(ch, Q, yc), 1, 1e-9);
// Normal depth satisfies Manning: Q = (1/n) A R^(2/3) S^(1/2)
const yn = V.normalDepth(ch, Q), A = 5 * yn, R = A / (5 + 2 * yn); near(A * Math.pow(R, 2 / 3) * Math.sqrt(0.0005) / 0.015, Q, 1e-9); near(yn, 2.3584, 1e-4);

// Profile classification
assert.strictEqual(V.classify(ch, Q, 4).name, 'M1'); assert.strictEqual(V.classify(ch, Q, 2).name, 'M2'); assert.strictEqual(V.classify(ch, Q, 0.5).name, 'M3');
const steep = { ...ch, S0: 0.02 }; assert.strictEqual(V.slopeType(steep, Q).type, 'S');
assert.strictEqual(V.classify(steep, Q, 3).name, 'S1'); assert.strictEqual(V.classify(steep, Q, 0.9).name, 'S2'); assert.strictEqual(V.classify(steep, Q, 0.2).name, 'S3');
assert.strictEqual(V.classify({ ...ch, S0: 0 }, Q, 2).name, 'H2'); assert.strictEqual(V.classify({ ...ch, S0: 0 }, Q, 0.5).name, 'H3');
assert.strictEqual(V.classify({ ...ch, S0: -0.001 }, Q, 2).name, 'A2'); assert.strictEqual(V.normalDepth({ ...ch, S0: 0 }, Q), null);
// Critical slope: choose S0 so that yn = yc
const Sc = Math.pow(0.015 * Q / (5 * yc * Math.pow(5 * yc / (5 + 2 * yc), 2 / 3)), 2); assert.strictEqual(V.slopeType({ ...ch, S0: Sc }, Q).type, 'C');

// One direct step by hand, y = 4.0 -> 3.9 m
const st = y => { const a = 5 * y, r = a / (5 + 2 * y), v = Q / a; return { E: y + v * v / (2 * g), Sf: 0.015 ** 2 * v * v / Math.pow(r, 4 / 3) }; };
const p1 = st(4), p2 = st(3.9), dx = (p2.E - p1.E) / (0.0005 - (p1.Sf + p2.Sf) / 2);
near(V.directStep(ch, Q, 4, 3.9, 1)[1].x, dx, 1e-12); assert.ok(dx < 0); // the step goes upstream

// Direct step (many steps) vs Simpson integration of dx/dy = (1 - Fr^2)/(S0 - Sf), y from 4 to 3 m
const fx = y => (1 - V.Fr2(ch, Q, y)) / (0.0005 - V.Sf(ch, Q, y)); let n = 2000, h = (3 - 4) / n, sum = fx(4) + fx(3);
for (let i = 1; i < n; i++) sum += (i % 2 ? 4 : 2) * fx(4 + i * h); const Lsimp = sum * h / 3;
const ds = V.directStep(ch, Q, 4, 3, 400); near(ds[ds.length - 1].x, Lsimp, 1e-4);
// RK4 marched over that same distance lands on y = 3 m
const rk = V.rk4(ch, Q, 4, Lsimp, 2000); near(rk[rk.length - 1].y, 3, 1e-5);

// Hydraulic jump, rectangular: Belanger y2/y1 = (sqrt(1 + 8 Fr1^2) - 1)/2 and head loss (y2 - y1)^3 / (4 y1 y2)
const y1 = 0.4, Fr1 = q / (y1 * Math.sqrt(g * y1)), y2 = y1 / 2 * (Math.sqrt(1 + 8 * Fr1 * Fr1) - 1);
const j = V.jump(ch, Q, y1); near(j.y2, y2, 1e-8); near(j.Fr1, Fr1, 1e-9); near(j.dE, (y2 - y1) ** 3 / (4 * y1 * y2), 1e-6);
near(V.sequentDepth(ch, Q, y2), y1, 1e-8); // works from either side
// Trapezoidal jump: momentum function equal on both sides
const tr = { b: 3, z: 1.5, n: 0.014, S0: 0.001 }; const jt = V.jump(tr, 15, 0.3);
near(V.momentum(tr, 15, jt.y1), V.momentum(tr, 15, jt.y2), 1e-9); assert.ok(jt.y2 > V.criticalDepth(tr, 15));

// Sluice gate on a mild slope: the M3 curve ends where its depth's sequent equals yn
const gj = V.jumpBelowGate(ch, Q, 0.35); near(V.sequentDepth(ch, Q, gj.y1Star), yn, 1e-7); assert.ok(gj.x > 0 && !gj.drowned);
near(gj.profile[gj.profile.length - 1].y, gj.y1Star, 1e-12);
assert.ok(V.jumpBelowGate(ch, Q, 0.6).drowned); // gate depth deeper than the required pre-jump depth: drowned jump
assert.throws(() => V.jumpBelowGate(steep, Q, 0.3), /mild/);

// Errors
assert.throws(() => V.criticalDepth({ ...ch, n: 0 }, Q)); assert.throws(() => V.criticalDepth(ch, -1));
console.log('all gvf tests passed');

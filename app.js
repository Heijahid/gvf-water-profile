(function () {
  const $ = id => document.getElementById(id), v = id => parseFloat($(id).value), f = (x, d = 3) => (x === null || x === undefined) ? '–' : x.toFixed(d);
  const ch = () => ({ b: v('b'), z: v('z') || 0, n: v('n'), S0: v('S0') });
  function plot(series, xl, yl) {
    const W = 680, H = 360, m = { l: 60, r: 14, t: 12, b: 40 }; const xs = [], ys = [];
    series.forEach(s => s.data.forEach(p => { xs.push(p[0]); ys.push(p[1]); }));
    let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys); const py = (y1 - y0) * 0.08 || 1; y0 -= py; y1 += py; if (x1 === x0) x1 = x0 + 1;
    const X = x => m.l + (x - x0) / (x1 - x0) * (W - m.l - m.r), Y = y => H - m.b - (y - y0) / (y1 - y0) * (H - m.t - m.b);
    const tick = (a, b) => { const r = (b - a) / 6, p = Math.pow(10, Math.floor(Math.log10(r))), s = [1, 2, 5, 10].map(k => k * p).find(k => k >= r); const o = []; for (let t = Math.ceil(a / s) * s; t <= b + 1e-9; t += s) o.push(t); return o; };
    let gg = '';
    tick(x0, x1).forEach(t => { gg += `<line x1="${X(t)}" x2="${X(t)}" y1="${m.t}" y2="${H - m.b}" stroke="#eef"/><text x="${X(t)}" y="${H - m.b + 14}" text-anchor="middle">${+t.toFixed(4)}</text>`; });
    tick(y0, y1).forEach(t => { gg += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(t)}" y2="${Y(t)}" stroke="#eef"/><text x="${m.l - 6}" y="${Y(t) + 4}" text-anchor="end">${+t.toFixed(4)}</text>`; });
    series.forEach(s => { gg += `<polyline fill="none" stroke="${s.color}" stroke-width="${s.w || 2}" ${s.dash ? 'stroke-dasharray="6 4"' : ''} points="${s.data.map(p => X(p[0]) + ',' + Y(p[1])).join(' ')}"/>`; });
    gg += `<text x="${(W + m.l) / 2}" y="${H - 6}" text-anchor="middle">${xl}</text><text transform="translate(14 ${H / 2}) rotate(-90)" text-anchor="middle">${yl}</text>`;
    return `<svg class="plot" viewBox="0 0 ${W} ${H}" role="img" aria-label="Water surface profile">${gg}</svg>`;
  }
  function draw(c, prof, st, extra) {
    const bed = p => -c.S0 * p.x, s = [{ data: prof.map(p => [p.x, bed(p)]), color: '#7a5c3a' }, { data: prof.map(p => [p.x, bed(p) + st.yc]), color: '#c0392b', dash: true, w: 1.5 }];
    if (st.yn) s.push({ data: prof.map(p => [p.x, bed(p) + st.yn]), color: '#2e8b57', dash: true, w: 1.5 });
    s.push({ data: prof.map(p => [p.x, bed(p) + p.y]), color: '#1d4e89', w: 2.5 }); if (extra) s.push(extra);
    $('plot').innerHTML = plot(s, 'Distance x (m), + downstream', 'Elevation above bed at x = 0 (m)');
  }
  const rows = prof => { const k = Math.max(1, Math.round(prof.length / 12)); return '<table><thead><tr><th>x (m)</th><th>y (m)</th><th>V (m/s)</th><th>Fr</th><th>E (m)</th><th>Sf</th></tr></thead><tbody>' + prof.filter((p, i) => i % k === 0 || i === prof.length - 1).map(p => `<tr><td>${f(p.x, 1)}</td><td>${f(p.y)}</td><td>${f(p.V)}</td><td>${f(p.Fr)}</td><td>${f(p.E)}</td><td>${p.Sf.toExponential(3)}</td></tr>`).join('') + '</tbody></table>'; };
  const guard = fn => { $('err').textContent = ''; try { fn(); } catch (e) { $('err').textContent = e.message; } };
  $('bP').onclick = () => guard(() => {
    const c = ch(), Q = v('Q'), y1 = v('y1'), cl = GVF.classify(c, Q, y1); let y2 = v('y2');
    if (!(y1 > 0)) throw new Error('Control depth must be positive');
    if (!(y2 > 0)) {
      if (cl.yn && (cl.name === 'M1' || cl.name === 'S2' || cl.name === 'S3')) y2 = cl.yn * (y1 > cl.yn ? 1.01 : 0.99);
      else if (cl.name === 'M2' || cl.name === 'H2' || cl.name === 'A2') y2 = cl.yc * 1.01;
      else if (cl.name === 'M3' || cl.name === 'H3' || cl.name === 'A3' || cl.name === 'C3') y2 = cl.yc * 0.99;
      else if (cl.name === 'S1' || cl.name === 'C1') y2 = cl.yc * 1.01;
      else throw new Error('Give an end depth for this profile');
    }
    const prof = GVF.directStep(c, Q, y1, y2, Math.max(1, Math.round(v('N')))), L = prof[prof.length - 1].x, rk = GVF.rk4(c, Q, y1, L, 4000);
    draw(c, prof, cl);
    $('res').innerHTML = `<p>Slope: <b>${{ M: 'mild', S: 'steep', C: 'critical', H: 'horizontal', A: 'adverse' }[cl.type]}</b>. yn = ${f(cl.yn)} m, yc = ${f(cl.yc)} m. Profile <b>${cl.name}</b>${cl.note ? ': ' + cl.note : ''}.</p>
<p>From ${f(y1)} m to ${f(y2)} m the profile is <b>${f(Math.abs(L), 1)} m</b> long, ${L < 0 ? 'upstream' : 'downstream'} of the control. RK4 check over the same distance ends at y = ${f(rk[rk.length - 1].y, 4)} m.</p>${rows(prof)}`;
  });
  $('bJ').onclick = () => guard(() => {
    const c = ch(), Q = v('Q'), r = GVF.jumpBelowGate(c, Q, v('yg'));
    if (r.drowned) { $('plot').innerHTML = ''; $('res').innerHTML = `<p>yn = ${f(r.yn)} m, yc = ${f(r.yc)} m. The pre-jump depth needed is ${f(r.y1Star)} m, but the gate releases ${f(v('yg'))} m, which is deeper. The jump is pushed against the gate and drowned (submerged).</p>`; return; }
    const j = r.jump, xe = r.x, tail = [r.profile[r.profile.length - 1]].concat([1, 2, 3].map(k => ({ x: xe + k * j.lengthApprox / 3 })));
    draw(c, r.profile.concat(tail.slice(1).map(p => ({ ...p, y: r.yn }))), r, { data: [[xe, -c.S0 * xe + j.y1], [xe + j.lengthApprox, -c.S0 * (xe + j.lengthApprox) + j.y2]], color: '#1d4e89', w: 2.5, dash: true });
    $('res').innerHTML = `<p>yn = ${f(r.yn)} m, yc = ${f(r.yc)} m. The jump needs a pre-jump depth of <b>${f(r.y1Star)} m</b> (its sequent depth is yn).</p>
<p>The M3 curve rises from ${f(v('yg'))} m at the gate to ${f(r.y1Star)} m. <b>The jump starts about ${f(xe, 1)} m below the gate.</b> Fr1 = ${f(j.Fr1, 2)}, energy lost in the jump = ${f(j.dE)} m, length ≈ 6·y2 = ${f(j.lengthApprox, 1)} m (rule of thumb for rectangular basins).</p>${rows(r.profile)}`;
  });
  $('bP').click();
})();

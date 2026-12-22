'use strict';
function createGuide($, element, jump, root) {
  const model = $('model'), controls = $('choices'), caption = $('caption');
  const blue = 'var(--blue)', red = 'var(--rust)', ink = 'var(--ink)',
        soft = 'var(--muted)', rule = 'var(--rule)', paper = 'var(--paper)';
  const { PI, sin, cos, log, exp, floor, abs, min, max, pow } = Math;

  const lessons = {
    divisor: [
      'Rescaled Lovász theta collapses onto the classical divisor Fourier series',
      'Divisor-function limit',
      'exact evaluation',
      'For large integer \\(n\\), the cycle-power theta number \\(T(n+y)\\) stays just below \\(n+y\\). Rescaling the deficit by \\(n\\) yields \\(E_n(y)=n(n+y-T(n+y))\\), which converges uniformly on \\([0,1]\\) to Balazard–Martin’s periodic divisor function \\(D_0(y)=2(\\varphi_2(0)-\\varphi_2(y))\\).',
      'Every Fourier coefficient of the limit is \\(-d(|m|)/(\\pi^2 m^2)\\), where \\(d(m)\\) counts the divisors of \\(m\\). Slide \\(n\\) to watch the graph-optimization curve lock onto \\(D_0(y)\\) with mean \\(\\pi^2/18\\) and midpoint \\(\\pi^2/16\\).',
      'thm:farey-transfer'
    ],
    transfer: [
      'Farey neighbors transfer cusp invariants with an absolute O(a/p²) law',
      'Uniform Farey transfer',
      'exact evaluation',
      'For any Farey neighbors \\(a/c\\) and \\(p/b\\) with \\(pc-ab=\\sigma\\in\\{\\pm 1\\}\\), the numerator-weighted cusp invariant \\(\\widetilde G(a/c)=a^2B(a/c)\\) satisfies \\(\\widetilde G(p/b)/\\widetilde G(a/c)=\\Lambda(\\delta)D^{-2\\delta}(1+O(a/p^2))\\), where \\(\\delta=\\sigma/a\\) and \\(D=p/a\\).',
      'The arbitrary smooth cutoff cancels identically at leading order, leaving the exact constant \\(-\\frac{\\pi^2}{18}\\frac{\\sigma a}{p^2}\\) for \\(\\widetilde G\\) and \\(+\\frac{\\pi^2}{36}\\frac{\\sigma a}{p^2}\\) for the single Sudler product \\(S_b/S_c\\). Choose a base rational to inspect both sides.',
      'thm:staircase'
    ],
    staircase: [
      'The Sudler ratio forms a purely atomic arithmetic staircase',
      'Complementary staircase R(x)',
      'exact product',
      'Factoring \\(B(a/c)\\) into Sudler products isolates the ratio \\(R_{\\mathbb{Q}}(a/c)=S_{2c}(\\zeta)/S_c(\\zeta)^2\\). Along unrestricted rational sequences approaching an irrational \\(x>2\\), it converges to the monotone pure-jump function \\(R(x)=2\\prod_{k\\ge 1}(1-\\frac{2}{\\lfloor kx\\rfloor(\\lfloor kx\\rfloor+1)})\\).',
      'Whereas \\(T(x)\\) is absolutely continuous with scaling exponent \\(1\\) at every irrational, \\(R(x)\\) is purely atomic with jumps \\(4\\zeta(3)/a^3+O(a^{-5})\\), pointwise Hölder exponent \\(3/\\mu(x)\\), and Hausdorff spectrum \\(\\dim_H=2\\alpha/3\\).',
      'thm:wilton-decomp'
    ],
    renorm: [
      'Three explicit subtractions peel off every arithmetic singularity',
      'Successive renormalizations',
      'exact jump values',
      'Telescoping the Farey transfer along continued-fraction convergents writes \\(\\log G(x)=-\\frac{2}{x}W(\\{x\\})+A_{\\mathrm{Wilton}}(x)\\). The correction \\(A_{\\mathrm{Wilton}}\\) is continuous at every irrational but has nonsummable jumps \\(J(a)=K/a+J_3(a)\\) at every rational.',
      'Subtracting the Marmi–Moussa–Yoccoz complex Brjuno trace \\(\\frac{K}{\\pi}\\widetilde H(x)\\) removes every \\(K/a\\) jump identically, and subtracting the convergent odd-zeta step function \\(S_3(x)\\) leaves a globally continuous residual \\(C\\in C^0((2,\\infty))\\).',
      'thm:diff-classification'
    ],
    cusps: [
      'The pentagon sits at an asymmetric rational cusp of T',
      'Pentagon cusps at 5/2',
      'exact evaluation',
      'At the pentagon ratio \\(5/2\\), \\(T(5/2)=\\vartheta(C_5)=\\sqrt{5}\\). Approaching from the left gives a vertical cusp \\(T(5/2)-T(5/2-h)\\asymp h^{3/5}\\); approaching from the right gives a flat cusp \\(T(5/2+h)-T(5/2)\\asymp h^{7/5}\\).',
      'In general, every reduced rational \\(a/c>2\\) has exponents \\(1-2/a\\) on the left and \\(1+2/a\\) on the right, yet the global Farey secant theorem proves \\(T\\) is differentiable at almost every irrational with \\(T\'(x)=2G(x)\\).',
      'prop:divisor'
    ]
  };

  let scene, state, identify;

  // Exact Bachoc-Pecher-Thiery evaluator on the a-grid (exact since deg(P) = c-1 and a > 2c)
  function TB(a, c) {
    let sumP = 0, sumPs2 = 0;
    const roots = [];
    for (let j = 1; j < c; j++) {
      const r = floor((j * a) / c);
      const sr = sin((PI * r) / a);
      roots.push(sr * sr);
    }
    for (let m = 0; m < a; m++) {
      const s = sin((PI * m) / a);
      const s2 = s * s;
      let P = 1;
      for (let j = 0; j < roots.length; j++) P *= 1 - s2 / roots[j];
      sumP += P;
      sumPs2 += P * s2;
    }
    return [sumP, sumPs2 / a];
  }

  function gcd(a, b) { return b ? gcd(b, a % b) : a; }

  function modInv(c, a) {
    let t = 0, newt = 1, r = a, newr = ((c % a) + a) % a;
    while (newr !== 0) {
      const q = floor(r / newr);
      [t, newt] = [newt, t - q * newt];
      [r, newr] = [newr, r - q * newr];
    }
    return t < 0 ? t + a : t;
  }

  function logGamma(z) {
    const g = 7;
    const p = [
      0.99999999999980993, 676.5203681218851, -1259.1392167224028,
      771.32342877765313, -176.61502916214059, 12.507343278686905,
      -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
    ];
    z -= 1;
    let x = p[0];
    for (let i = 1; i < g + 2; i++) x += p[i] / (z + i);
    const t = z + g + 0.5;
    return 0.5 * log(2 * PI) + (z + 0.5) * log(t) - t + log(x);
  }

  function Lambda(d) {
    return exp(2 * d * log(2 * PI) + 3 * logGamma(1 + d) - logGamma(1 - d) - logGamma(1 + 2 * d));
  }

  function logS(n, theta) {
    let s = 0;
    for (let j = 1; j <= n; j++) s += log(2 * abs(sin(PI * j * theta)));
    return s;
  }

  function E_lim(y) {
    let s = 0;
    for (let k = 1; k <= 120; k++) {
      const f = (k * y) - floor(k * y);
      s += (f * (1 - f)) / (k * k);
    }
    return 2 * s;
  }

  function R_stair(x) {
    let p = 2;
    for (let k = 1; k <= 180; k++) {
      const m = floor(k * x);
      p *= 1 - 2 / (m * (m + 1));
    }
    return p;
  }

  const path = (d, c = blue, w = 1.8, fill = 'none', extra = '') =>
    `<path d="${d}" stroke="${c}" stroke-width="${w}" fill="${fill}" ${extra}/>`;
  const line = (x, y, X, Y, c = soft, w = 1, dash = '') =>
    path(`M${x} ${y} L${X} ${Y}`, c, w, 'none', dash ? `stroke-dasharray="${dash}"` : '');
  const dot = (x, y, r, c = blue, f = c) =>
    `<circle cx="${x}" cy="${y}" r="${r}" stroke="${c}" stroke-width="1.4" fill="${f}"/>`;
  const txt = (x, y, t, c = ink, anchor = 'middle', form = '', scope = '') =>
    `<text x="${x}" y="${y}" fill="${c}" text-anchor="${anchor}" data-form-key="${form}" data-section="${scope}">${t}</text>`;
  const it = name => `<tspan font-style="italic">${name}</tspan>`;

  function mark() {
    if (!identify) return;
    for (const el of model.querySelectorAll('text[data-section]:not([data-section=""])')) {
      identify(el, el.dataset.formKey, el.dataset.section);
    }
  }

  function picture(h, g, desc) {
    model.innerHTML = `<svg viewBox="0 0 390 ${h}" role="img" aria-label="${desc}">${g}</svg>`;
    mark();
  }

  function summaryTable(title, rows) {
    const table = element('table', '', 'ltr-sums');
    let html = `<caption>${title}</caption>`;
    for (const [label, formula, val, cls] of rows) {
      html += `<tr${cls ? ` class="${cls}"` : ''}><th>${label}</th><td>${formula}</td><td>${val}</td></tr>`;
    }
    table.innerHTML = html;
    model.append(table);
  }

  function slider(name, mn, mx, step, format, paint) {
    const label = element('label', '', 'track'), input = element('input'),
          out = element('output'), title = element('span');
    title.innerHTML = name.replace(/ ([a-z])$/, ' <i>$1</i>');
    Object.assign(input, { type: 'range', min: mn, max: mx, step, value: state });
    function update() { state = +input.value; out.value = format(state); paint(state); }
    input.oninput = update;
    label.append(title, input, out);
    controls.append(label);
    update();
  }

  function choose(names, paint) {
    const buttons = names.map((name, i) => {
      const b = element('button', name);
      b.onclick = () => select(i);
      controls.append(b);
      return b;
    });
    function select(i) {
      state = i;
      buttons.forEach((b, j) => b.setAttribute('aria-pressed', String(i === j)));
      paint(i);
    }
    select(state);
  }

  // Scene 1: Divisor collapse
  function renderDivisor(n) {
    const H = 200, px0 = 38, px1 = 374, py0 = 20, py1 = 172;
    const X = y => px0 + y * (px1 - px0);
    const Y = v => py1 - (v / 0.72) * (py1 - py0);
    let g = line(px0, py1, px1, py1, rule, 1) + line(px0, py0, px0, py1, rule, 1);
    g += line(px0, Y(PI * PI / 18), px1, Y(PI * PI / 18), soft, 0.9, '3 3');
    g += txt(px0 + 4, Y(PI * PI / 18) - 5, 'mean π²/18', soft, 'start');
    let dLim = '';
    for (let i = 0; i <= 100; i++) {
      const y = i / 100;
      dLim += (i === 0 ? 'M' : 'L') + X(y).toFixed(1) + ' ' + Y(E_lim(y)).toFixed(1) + ' ';
    }
    g += path(dLim, ink, 1.9);
    const cMax = 14;
    const pts = [[0, 0], [1, 0]];
    for (let c = 1; c <= cMax; c++) {
      for (let s = 1; s < c; s++) {
        if (gcd(s, c) !== 1) continue;
        const a = n * c + s;
        const [Tval] = TB(a, c);
        pts.push([s / c, n * (a / c - Tval)]);
      }
    }
    pts.sort((u, v) => u[0] - v[0]);
    let dN = '', maxErr = 0;
    for (let i = 0; i < pts.length; i++) {
      const [y, val] = pts[i];
      maxErr = max(maxErr, abs(val - E_lim(y)));
      dN += (i === 0 ? 'M' : 'L') + X(y).toFixed(1) + ' ' + Y(val).toFixed(1) + ' ';
    }
    g += path(dN, red, 1.4, 'none', 'stroke-dasharray="4 2"');
    const [Tmid] = TB(2 * n + 1, 2);
    const Emid = n * (n + 0.5 - Tmid);
    g += dot(X(0.5), Y(Emid), 3.4, red, red);
    g += txt(X(0.5) + 8, Y(Emid) - 7, it('E') + 'ₙ(½)', red, 'start', 'E_n', 'sec:intro');
    g += txt(X(0.22), Y(E_lim(0.22)) - 8, it('D') + '₀(' + it('y') + ')', ink, 'end', 'D_0', 'sec:intro');
    g += txt(px0, py1 + 15, '0', soft) + txt(X(0.5), py1 + 15, '½', soft) + txt(px1, py1 + 15, '1', soft);
    picture(H, g, `Rescaled theta deficit E_${n}(y) compared with the divisor Fourier series D_0(y)`);
    summaryTable(`Scaling comparison at n = ${n}`, [
      ['Midpoint deficit', `<i>E</i><sub>${n}</sub>(½)`, Emid.toFixed(5)],
      ['Exact divisor limit', '<i>D</i><sub>0</sub>(½) = π²/16', (PI * PI / 16).toFixed(5)],
      ['Max error on Farey mesh', '‖<i>E</i><sub><i>n</i></sub> − <i>D</i><sub>0</sub>‖<sub>∞</sub>', maxErr.toFixed(5), 'accent']
    ]);
    caption.innerHTML = 'Solid curve: Balazard–Martin divisor series <i>D</i><sub>0</sub>(<i>y</i>). Dashed curve: exact cycle-power deficit <i>E</i><sub><i>n</i></sub>(<i>y</i>) = <i>n</i>(<i>n</i> + <i>y</i> − <i>T</i>(<i>n</i> + <i>y</i>)).';
  }

  // Scene 2: Farey transfer collapse onto +-pi^2/18
  function renderTransfer(idx) {
    const bases = [[5, 2], [7, 3], [13, 5], [34, 13]];
    const [a, c] = bases[idx];
    const H = 200, px0 = 42, px1 = 374, py0 = 20, py1 = 172;
    const X = D => px0 + ((D - 1) / 10) * (px1 - px0);
    const Y = v => py1 - ((v + 0.72) / 1.44) * (py1 - py0);
    const cG = PI * PI / 18;
    let g = line(px0, Y(0), px1, Y(0), rule, 0.9);
    g += line(px0, Y(cG), px1, Y(cG), ink, 0.9, '3 3');
    g += line(px0, Y(-cG), px1, Y(-cG), ink, 0.9, '3 3');
    g += txt(px1 - 2, Y(cG) - 5, '+π²/18', ink, 'end');
    g += txt(px1 - 2, Y(-cG) + 12, '−π²/18', ink, 'end');
    const [, B0] = TB(a, c);
    const Gt0 = a * a * B0;
    const p0 = modInv(c, a), b0 = (p0 * c - 1) / a;
    let lastRelG = 0, lastRelS = 0;
    for (const sig of [-1, 1]) {
      let dP = '';
      for (let k = 1; k <= 9; k++) {
        const p = sig === 1 ? k * a + p0 : k * a + (a - p0);
        const b = sig === 1 ? k * c + b0 : k * c + (c - b0);
        const D = p / a, del = sig / a;
        const [, B1] = TB(p, b);
        const Gt1 = p * p * B1;
        const pred = Gt0 * Lambda(del) * pow(D, -2 * del);
        const scaled = (p * p / a) * (Gt1 - pred) / pred;
        if (k === 9 && sig === -1) {
          lastRelG = scaled;
          const lhsS = exp(logS(b, a / p) - logS(c, p / a));
          const rhsS = exp(logGamma(1 - del)) * pow(D / (2 * PI), del);
          lastRelS = (p * p / a) * (lhsS - rhsS) / rhsS;
        }
        const x = X(D), y = Y(scaled);
        dP += (dP ? 'L' : 'M') + x.toFixed(1) + ' ' + y.toFixed(1) + ' ';
        g += dot(x, y, 2.8, sig === -1 ? red : blue, sig === -1 ? red : paper);
      }
      g += path(dP, sig === -1 ? red : blue, 1.5, 'none', sig === 1 ? 'stroke-dasharray="4 2"' : '');
    }
    g += txt(px0 + 4, py0 + 10, it('G̃') + ' transfer', red, 'start', '\\widetilde G', 'paper-start');
    g += txt(px0, py1 + 15, it('D') + ' = 1', soft, 'middle', 'D', 'paper-start');
    g += txt(px1, py1 + 15, it('D') + ' = 11', soft, 'middle', 'D', 'paper-start');
    picture(H, g, `Normalized O(a/p^2) transfer error for base rational ${a}/${c}`);
    summaryTable(`Base rational a/c = ${a}/${c} at k = 9 (σ = −1)`, [
      ['Normalized G̃ error', '(<i>p</i>²/<i>a</i>)·rel(<i>G̃</i>)', lastRelG.toFixed(4)],
      ['Asymptotic constant', '+π²/18', (+cG).toFixed(4)],
      ['Normalized Sudler error', '(<i>p</i>²/<i>a</i>)·rel(<i>S</i><sub><i>b</i></sub>/<i>S</i><sub><i>c</i></sub>)', lastRelS.toFixed(4), 'accent']
    ]);
    caption.innerHTML = 'Filled red dots: left Farey neighbors (σ = −1, approaching +π²/18). Open blue dots: right neighbors (σ = +1, approaching −π²/18).';
  }

  // Scene 3: Arithmetic staircase R(x)
  function renderStaircase(x) {
    const H = 196, px0 = 42, px1 = 374, py0 = 18, py1 = 168;
    const X = u => px0 + (u - 2) * (px1 - px0);
    const YR = v => py1 - ((v - 1) / 0.56) * (py1 - py0);
    let g = line(px0, py1, px1, py1, rule, 1) + line(px0, py0, px0, py1, rule, 1);
    let dR = '';
    for (let i = 1; i <= 96; i++) {
      const u = 2 + i / 100;
      dR += (i === 1 ? 'M' : 'L') + X(u).toFixed(1) + ' ' + YR(R_stair(u)).toFixed(1) + ' ';
    }
    g += path(dR, blue, 1.8);
    const rx = R_stair(x);
    const peano = 1 + (PI * PI / 24) * (x - 2) * (x - 2);
    g += line(X(x), py0, X(x), py1, red, 0.9, '3 3');
    g += dot(X(x), YR(rx), 3.6, red, red);
    g += txt(X(2.72), YR(R_stair(2.72)) - 10, it('R') + '(' + it('x') + ')', blue, 'middle', 'R', 'paper-start');
    g += txt(px0, py1 + 15, '2', soft) + txt(X(2.5), py1 + 15, '5/2', soft) + txt(px1, py1 + 15, '3', soft);
    picture(H, g, `Sudler staircase R(x) on [2, 3] marked at x = ${x.toFixed(2)}`);
    summaryTable(`Arithmetic staircase at x = ${x.toFixed(2)}`, [
      ['Staircase value', '<i>R</i>(<i>x</i>)', rx.toFixed(5)],
      ['Quadratic Peano model near 2⁺', '1 + (π²/24)(<i>x</i>−2)²', peano.toFixed(5)],
      ['Jump at pentagon 5/2', 'Δ log <i>R</i>(5/2) ≈ 4ζ(3)/125', (4 * 1.2020569 / 125).toFixed(5), 'accent']
    ]);
    caption.innerHTML = 'Purely atomic limit of <i>R</i><sub>ℚ</sub>(<i>a</i>/<i>c</i>) = <i>S</i><sub>2<i>c</i></sub>/<i>S</i><sub><i>c</i></sub>². Every rational <i>a</i>/<i>c</i> contributes a positive jump 4ζ(3)/<i>a</i>³ + <i>O</i>(<i>a</i>⁻⁵).';
  }

  // Scene 4: 4-stage singularity subtractions
  function renderRenorm(stage) {
    const labels = [
      'Stage 1: raw log G(x)',
      'Stage 2: A_Wilton(x)',
      'Stage 3: A_ren(x) = A_Wilton − (K/π)H̃',
      'Stage 4: C(x) = A_ren − S₃'
    ];
    const forms = [
      ['G', 'paper-start'],
      ['A_{\\mathrm{Wilton}}', 'paper-start'],
      ['A_{\\mathrm{ren}}', 'sec:wilton-pgl2'],
      ['C', 'paper-start']
    ];
    const desc = [
      'Raw log G(x) has dense logarithmic divergences governed by −(2/x)W({x}).',
      'Subtracting −(2/x)W({x}) leaves A_Wilton(x), continuous at irrationals with nonsummable rational jumps K/a + J₃(a).',
      'Subtracting the inverted complex Brjuno trace (K/π)H̃(x) removes K/a identically at every rational.',
      'Subtracting the convergent odd-zeta step function S₃(x) yields C ∈ C⁰((2,∞)) and globally continuous PGL₂(ℤ) defects for Q_*.'
    ];
    const jumps = [1.03841, 1.03841, 0.02988, 0.00000];
    const barW = 240;
    let g = '';
    for (let i = 0; i < 4; i++) {
      const y = 26 + i * 40;
      const frac = i === 0 ? 1.0 : jumps[i] / 1.03841;
      const active = i === stage;
      g += `<rect x="34" y="${y}" width="${max(5, barW * frac).toFixed(1)}" height="18" fill="${active ? blue : rule}" rx="2"/>`;
      g += txt(34, y - 5, labels[i], active ? ink : soft, 'start', forms[i][0], forms[i][1]);
      g += txt(34 + max(5, barW * frac) + 7, y + 13,
        i === 0 ? 'diverges' : (jumps[i] === 0 ? '0 (continuous)' : 'jump ' + jumps[i].toFixed(4)),
        active ? red : soft, 'start');
    }
    picture(188, g, labels[stage]);
    summaryTable('Jump budget at the pentagon r = 5/2', [
      ['Leading Brjuno jump', '<i>K</i>/5 = 4(log 2π − γ)/5', '+1.00853'],
      ['Odd-zeta residual jump', '<i>J</i><sub>3</sub>(5)', '+0.02988'],
      ['Remaining jump at stage ' + (stage + 1), labels[stage].split(':')[1].trim(), stage === 0 ? '∞' : jumps[stage].toFixed(5), 'accent']
    ]);
    caption.textContent = desc[stage];
  }

  // Scene 5: Pentagon cusps at 5/2
  function renderCusps(kMax) {
    const H = 200, px0 = 42, px1 = 374, py0 = 20, py1 = 172;
    const T0 = Math.sqrt(5);
    const [, B0] = TB(5, 2);
    const G0 = 4 * B0;
    const X = h => px0 + ((h + 0.08) / 0.16) * (px1 - px0);
    const Y = v => py1 - ((v - (T0 - 0.14)) / 0.22) * (py1 - py0);
    let g = line(X(0), py0, X(0), py1, rule, 1, '3 3');
    g += line(px0, Y(T0), px1, Y(T0), rule, 0.9, '3 3');
    const cL = (2 / (1 - 2 / 5)) * G0 * Lambda(-1 / 5) * pow(2, 3 / 5);
    const cR = (2 / (1 + 2 / 5)) * G0 * Lambda(1 / 5) * pow(2, 7 / 5);
    let dL = '', dR = '';
    for (let i = 0; i <= 40; i++) {
      const h = (i / 40) * 0.075;
      dL += (i === 0 ? 'M' : 'L') + X(-h).toFixed(1) + ' ' + Y(T0 - cL * pow(h, 3 / 5)).toFixed(1) + ' ';
      dR += (i === 0 ? 'M' : 'L') + X(h).toFixed(1) + ' ' + Y(T0 + cR * pow(h, 7 / 5)).toFixed(1) + ' ';
    }
    g += path(dL, red, 1.6) + path(dR, blue, 1.6);
    let lastL = 0, lastR = 0, lastH = 0;
    for (let k = 2; k <= kMax; k++) {
      const aL = 5 * k + 2, cL_ = 2 * k + 1;
      const aR = 5 * k + 3, cR_ = 2 * k + 1;
      const hL = 2.5 - aL / cL_, hR = aR / cR_ - 2.5;
      const [TL] = TB(aL, cL_), [TR] = TB(aR, cR_);
      if (hL < 0.078) g += dot(X(-hL), Y(TL), 2.6, red, red);
      if (hR < 0.078) g += dot(X(hR), Y(TR), 2.6, blue, paper);
      if (k === kMax) { lastL = T0 - TL; lastR = TR - T0; lastH = hL; }
    }
    g += dot(X(0), Y(T0), 3.6, ink, ink);
    g += txt(X(-0.045), Y(T0 - 0.095), 'left: h^(3/5)', red, 'middle', 'h', 'paper-start');
    g += txt(X(0.045), Y(T0 + 0.03), 'right: h^(7/5)', blue, 'middle', 'h', 'paper-start');
    g += txt(X(0), py1 + 15, '5/2', ink, 'middle', 'C_5', 'sec:intro');
    picture(H, g, `Asymmetric cusps of T(r) at the pentagon point 5/2 up to Farey index k = ${kMax}`);
    summaryTable(`Farey neighbors at index k = ${kMax} (h = ${lastH.toFixed(4)})`, [
      ['Left drop', '<i>T</i>(5/2) − <i>T</i>(5/2 − <i>h</i>) ∝ <i>h</i><sup>3/5</sup>', lastL.toFixed(5)],
      ['Right rise', '<i>T</i>(5/2 + <i>h</i>) − <i>T</i>(5/2) ∝ <i>h</i><sup>7/5</sup>', lastR.toFixed(5)],
      ['Asymmetry ratio', 'Δ<sub>left</sub> / Δ<sub>right</sub>', (lastL / lastR).toFixed(1) + '×', 'accent']
    ]);
    caption.innerHTML = 'Red: left Farey neighbors (5<i>k</i>+2)/(2<i>k</i>+1) climbing with vertical tangent <i>h</i><sup>3/5</sup>. Blue: right neighbors (5<i>k</i>+3)/(2<i>k</i>+1) leaving flatly as <i>h</i><sup>7/5</sup>.';
  }

  function draw() {
    controls.replaceChildren();
    switch (scene) {
      case 'divisor': slider('Integer n', 2, 32, 1, v => String(v), renderDivisor); break;
      case 'transfer': choose(['5/2', '7/3', '13/5', '34/13'], renderTransfer); break;
      case 'staircase': slider('Point x', 2.05, 2.95, 0.01, v => v.toFixed(2), renderStaircase); break;
      case 'renorm': choose(['log G', 'A_Wilton', 'A_ren', 'C(x)'], renderRenorm); break;
      case 'cusps': slider('Farey index k', 2, 30, 1, v => String(v), renderCusps); break;
    }
  }

  function show(key, claim, node, renderMath) {
    const step = profile.visuals[key];
    scene = step?.scene;
    if (!step) return;
    if (!scene) return showPlate($, element, step, node);
    state = { divisor: 8, transfer: 0, staircase: 2.50, renorm: 3, cusps: 10 }[scene];
    const [title, heading, kind, intro, lesson, next] = lessons[scene];
    $('number').textContent = node.number;
    $('page').href = pdf(node.page);
    $('page').textContent = 'Paper · p. ' + node.page + ' ↗';
    $('guideTitle').textContent = title;
    $('figtitle').textContent = heading;
    $('kind').textContent = kind;
    for (const a of root.querySelectorAll('.chapters a:not(#indexLink)')) {
      if (profile.visuals[a.hash.slice(1)]?.scene === scene) a.setAttribute('aria-current', 'page');
      else a.removeAttribute('aria-current');
    }
    $('plate').hidden = true;
    $('text').replaceChildren(element('h3', title), element('p', intro), element('p', lesson));
    if (next && profile.visuals[next]) {
      $('text').append(jump(next, lessons[profile.visuals[next].scene][1] + ' →'));
    }
    renderMath?.($('text'));
    draw();
  }

  return {
    show,
    identify(fn) { identify = fn; if (scene) mark(); },
    save: () => ({ scene, state }),
    restore(s) { if (scene && s?.scene === scene) { state = s.state; draw(); } }
  };
}

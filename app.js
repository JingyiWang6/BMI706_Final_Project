/* sci-Plex Explorer v1
   Top: UMAP of every single cell, with the same controls and look as v0 (color by, filters, vehicle).
   Bottom: dose x gene heatmap for one drug and cell line (change vs vehicle), linked to the filters above.
   Any of D.allGenes can be selected; its data are loaded on demand from data/genes/NNNNN.js. */
(function () {
  const D = window.SCIPLEX;
  const C = D.cells;                        // sampled cells that carry gene expression
  const A = window.CELLS, NA = A.x.length;  // every kept cell: x, y, cl, drug (-1 = vehicle), dose
  const N = C.x.length, G = D.genes.length, ND = D.drugs.length;
  const AG = D.allGenes, FEAT = D.featuredAll; // all searchable genes; featured gene -> index in AG
  const featOf = new Map(FEAT.map((g, f) => [g, f]));
  const PER_CL = ND * 4 + 1;
  const cond = (k, d, s) => k * PER_CL + 1 + d * 4 + s, vehCond = k => k * PER_CL;
  const nz = x => (Number.isNaN(x) ? null : x);

  const CL_COL = ['#7F77DD', '#1D9E75', '#EF9F27'];
  const DOSE_LABEL = D.doses.map(d => (d >= 1000 ? d / 1000 + ' µM' : d + ' nM'));
  const DOSE_COL = ['#FDCC8A', '#FC8D59', '#D7301F', '#7F0000'];
  const GREY = '#E4E4E4';
  const RDBU = [[0, '#2166AC'], [0.25, '#92C5DE'], [0.5, '#F7F7F7'], [0.75, '#F4A582'], [1, '#B2182B']];
  const BLUES = [[0, '#D6E4F5'], [1, '#08306B']];
  const FONT = { family: '"Segoe UI", system-ui, sans-serif', size: 12, color: '#111' };
  const AXIS = { showline: true, linecolor: '#111', linewidth: 1.5, showgrid: false, zeroline: false, fixedrange: true };

  // compounds in alphabetical order (as in v0): one hue each
  const ALPHA = D.drugs.map((_, i) => i).sort((a, b) => D.drugs[a].name.localeCompare(D.drugs[b].name));
  const RANK = new Int16Array(ND);
  ALPHA.forEach((d, r) => { RANK[d] = r; });
  const compoundColor = d => 'hsl(' + Math.round(RANK[d] * 360 / ND) + ',70%,45%)';

  const el = id => document.getElementById(id);
  const signed = x => (x >= 0 ? '+' : '') + x.toFixed(2);
  const range = (a, b) => Array.from({ length: b - a }, (_, i) => a + i);

  // UMAP filters (-1 = All); the heatmap shows hmDrug in hmCl and follows the filters when one is picked
  const state = { colorBy: 'cell_line', cl: -1, drug: -1, dose: -1, vehicle: true, gene: 0, hmCl: 0, hmDrug: 0, hmDose: 2 };

  // one diverging colour range for every "change vs vehicle" value
  const absAll = [];
  D.change.forEach(a => a.forEach(b => b.forEach(v => { if (v) for (const x of v) absAll.push(Math.abs(x)); })));
  absAll.sort((a, b) => a - b);
  const cMax = Math.max(0.5, absAll[Math.floor(absAll.length * 0.98)] || 1);

  // ------------------------------------------------- per-gene files
  const geneCache = new Map(), waiting = {};
  let GD = null; // selected gene: level[cond], rep[cond * 2 + r], expr[sampled cell]
  window.SCIPLEX_GENE = (k, b64) => { const cb = waiting[k]; delete waiting[k]; if (cb) cb(b64); };
  async function decodeGene(b64) {
    const bin = Uint8Array.from(atob(b64), c => c.charCodeAt(0));
    const buf = await new Response(new Blob([bin]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
    const dv = new DataView(buf), u8 = new Uint8Array(buf);
    let o = 0;
    const nc = dv.getUint32(o, true); o += 4;
    const q = () => { const v = dv.getUint16(o, true); o += 2; return v === 65535 ? NaN : v / 1000; };
    const level = new Float32Array(nc), rep = new Float32Array(2 * nc);
    for (let i = 0; i < nc; i++) level[i] = q();
    for (let i = 0; i < 2 * nc; i++) rep[i] = q();
    const nnz = dv.getUint32(o, true); o += 4;
    const expr = new Float32Array(N), vo = o + 4 * nnz;
    for (let j = 0; j < nnz; j++) expr[dv.getUint32(o + 4 * j, true)] = u8[vo + j] / 10;
    return { level, rep, expr };
  }
  function loadGene(k) {
    if (geneCache.has(k)) return Promise.resolve(geneCache.get(k));
    return new Promise((res, rej) => {
      waiting[k] = res;
      const sc = document.createElement('script');
      sc.src = 'data/genes/' + String(k).padStart(5, '0') + '.js?v=1';
      sc.onload = () => sc.remove();
      sc.onerror = () => { delete waiting[k]; sc.remove(); rej(new Error('missing file')); };
      document.head.appendChild(sc);
    }).then(decodeGene).then(gd => {
      geneCache.set(k, gd);
      if (geneCache.size > 40) geneCache.delete(geneCache.keys().next().value);
      return gd;
    });
  }
  let geneToken = 0;
  function selectGene(k, extra) {
    const t = ++geneToken;
    el('geneMsg').textContent = geneCache.has(k) ? '' : 'loading ' + AG[k] + '…';
    loadGene(k).then(gd => {
      if (t !== geneToken) return;
      el('geneMsg').textContent = '';
      GD = gd;
      set(Object.assign({ gene: k }, extra || {}));
    }, () => { if (t === geneToken) el('geneMsg').textContent = 'could not load ' + AG[k] + ' (data/genes missing?)'; });
  }
  const lvl = c => nz(GD.level[c]);
  const chg = (k, d, s) => { const a = lvl(cond(k, d, s)), b = lvl(vehCond(k)); return a == null || b == null ? null : a - b; };

  function pickDefaults() {
    let best = -1;
    D.drugs.forEach((_, d) => {
      const v = D.change[state.hmCl][d][state.hmDose];
      if (!v) return;
      const s = v.reduce((a, x) => a + Math.abs(x), 0);
      if (s > best) { best = s; state.hmDrug = d; }
    });
    const v = D.change[state.hmCl][state.hmDrug][state.hmDose];
    if (v) state.gene = FEAT[v.reduce((bi, x, i) => (Math.abs(x) > Math.abs(v[bi]) ? i : bi), 0)];
  }

  function set(patch) {
    Object.assign(state, patch);
    if (state.cl >= 0) state.hmCl = state.cl;
    if (state.drug >= 0) state.hmDrug = state.drug;
    if (state.dose >= 0) state.hmDose = state.dose;
    render();
  }

  // ------------------------------------------------------------ UMAP (v0)
  let curves = []; // for each UMAP trace: [cell indices, source], to find the cell line of a clicked point
  function trace(name, idx, src, marker) {
    curves.push([idx, src]);
    const n = idx.length, x = new Float32Array(n), y = new Float32Array(n), text = new Array(n);
    for (let j = 0; j < n; j++) {
      const i = idx[j];
      x[j] = src.x[i]; y[j] = src.y[i];
      text[j] = src.drug[i] < 0
        ? 'Vehicle<br>' + D.cellLines[src.cl[i]]
        : D.drugs[src.drug[i]].name + '<br>' + DOSE_LABEL[src.dose[i]] + '<br>' + D.cellLines[src.cl[i]];
    }
    return { type: 'scattergl', mode: 'markers', name, x, y, text, hovertemplate: '%{text}<extra></extra>', marker };
  }

  const conditions = [];
  const CONDITION_COLOR = ['#176B9B', '#AB457B', '#92600B', '#17764C'];
  let comparisonRevision = 0;
  const conditionLabel = ({ cl, drug, dose }) => [D.cellLines[cl], D.drugs[drug].name, DOSE_LABEL[dose]].join(' · ');

  function exactCondition() {
    const { cl, drug, dose } = state;
    if (cl < 0 || drug < 0 || dose < 0 || !D.nCells[cl][drug][dose]) return null;
    return { cl, drug, dose, key: cond(cl, drug, dose) };
  }

  function updateComparisonControls() {
    const candidate = exactCondition();
    el('addCondition').disabled = !candidate || conditions.length >= 4 ||
      conditions.some(condition => condition.key === candidate.key);
    el('comparisonLayout').disabled = conditions.length < 2;
    const colorSelect = el('colorBy');
    colorSelect.disabled = conditions.length > 0;
    colorSelect.querySelector('[value=condition]').disabled = !conditions.length;
    colorSelect.value = conditions.length ? 'condition' : state.colorBy;
    el('clearConditions').disabled = !conditions.length;
  }

  function redrawComparison(resetView) {
    if (resetView) comparisonRevision++;
    el('conditions').replaceChildren(...conditions.map((condition, index) => {
      const button = document.createElement('button');
      const label = conditionLabel(condition);
      button.type = 'button';
      const swatch = document.createElement('span');
      swatch.className = 'condition-swatch';
      swatch.style.backgroundColor = condition.color;
      swatch.setAttribute('aria-hidden', 'true');
      button.append(swatch, label + ' ×');
      button.setAttribute('aria-label', 'Remove ' + label);
      button.addEventListener('click', () => {
        conditions.splice(index, 1);
        redrawComparison(true);
      });
      return button;
    }));
    updateComparisonControls();
    if (GD) renderUmap();
  }

  function renderComparison() {
    const side = conditions.length > 1 && el('comparisonLayout').value === 'side';
    const panelCount = side ? conditions.length : 1;
    const groups = new Map(conditions.map(condition => [condition.key, []]));
    const vehicle = new Map(conditions.map(condition => [condition.cl, []]));
    for (let i = 0; i < NA; i++) {
      if (A.drug[i] >= 0) groups.get(cond(A.cl[i], A.drug[i], A.dose[i]))?.push(i);
      else if (state.vehicle) vehicle.get(A.cl[i])?.push(i);
    }
    const layout = {
      margin: { l: 40, r: 10, t: side ? 40 : 10, b: 65 },
      hovermode: 'closest', dragmode: 'pan', uirevision: 'comparison-' + comparisonRevision,
      legend: { itemsizing: 'constant', orientation: 'h', y: -0.2 },
    };
    if (side) layout.annotations = [];
    const traces = [];
    const shownVehicle = new Set();
    let treatedCount = 0, vehicleCount = 0;
    curves = [];
    for (let panel = 0; panel < panelCount; panel++) {
      const axis = panel ? String(panel + 1) : '';
      const relevant = side ? [conditions[panel]] : conditions;
      const plotTrace = (name, indices, source, marker) => ({
        ...trace(name, indices, source, marker), xaxis: 'x' + axis, yaxis: 'y' + axis,
      });
      if (state.vehicle) {
        for (const cl of new Set(relevant.map(condition => condition.cl))) {
          const indices = vehicle.get(cl);
          if (!indices.length) continue;
          const control = plotTrace(D.cellLines[cl] + ' vehicle', indices, A, { size: 2, color: '#BDBDBD', opacity: 0.7 });
          control.legendgroup = 'vehicle-' + cl;
          control.showlegend = !shownVehicle.has(cl);
          shownVehicle.add(cl);
          vehicleCount += indices.length;
          traces.push(control);
        }
      }
      for (const condition of relevant) {
        const indices = groups.get(condition.key);
        const size = indices.length > 100000 ? 2 : indices.length > 5000 ? 3 : 5;
        const layer = plotTrace(conditionLabel(condition), indices, A, {
          size, color: condition.color, opacity: 0.7,
        });
        layer.legendgroup = 'condition-' + condition.key;
        traces.push(layer);
        treatedCount += indices.length;
      }
      const gap = side ? 0.05 : 0;
      const width = (1 - gap * (panelCount - 1)) / panelCount;
      const start = panel * (width + gap);
      layout['xaxis' + axis] = { title: 'UMAP 1', domain: [start, start + width], anchor: 'y' + axis, zeroline: false };
      layout['yaxis' + axis] = { title: panel ? '' : 'UMAP 2', anchor: 'x' + axis, zeroline: false };
      if (side) {
        if (panel) {
          layout['xaxis' + axis].matches = 'x';
          layout['yaxis' + axis].matches = 'y';
        }
        layout.annotations.push({
          x: start + width / 2, y: 1.04, xref: 'paper', yref: 'paper', showarrow: false,
          text: conditionLabel(relevant[0]).replace(/&/g, '&amp;').replace(/</g, '&lt;'),
        });
      } else layout.yaxis.scaleanchor = 'x';
    }
    el('count').textContent = treatedCount.toLocaleString() + ' treated cells' +
      (vehicleCount ? ', ' + vehicleCount.toLocaleString() + (side ? ' vehicle points' : ' vehicle cells') : '') + ' shown';
    Plotly.react('umap', traces, layout, { responsive: true, scrollZoom: true, displayModeBar: false });
  }

  function renderUmap() {
    if (conditions.length) {
      renderComparison();
      wireUmapClick();
      return;
    }
    const { cl, drug, dose, colorBy } = state;
    const pass = (src, i) => src.drug[i] >= 0 && (cl < 0 || src.cl[i] === cl) && (drug < 0 || src.drug[i] === drug) && (dose < 0 || src.dose[i] === dose);
    const sel = [];
    for (let i = 0; i < NA; i++) if (pass(A, i)) sel.push(i);
    const size = sel.length > 100000 ? 2 : sel.length > 5000 ? 3 : 5;
    const dot = color => ({ size, color, opacity: 0.7 });

    const traces = [];
    curves = [];
    let nVeh = 0;
    if (state.vehicle) {
      const veh = [];
      for (let i = 0; i < NA; i++) if (A.drug[i] < 0 && (cl < 0 || A.cl[i] === cl)) veh.push(i);
      nVeh = veh.length;
      traces.push(trace('Vehicle (control)', veh, A, { size: 2, color: '#BDBDBD', opacity: 0.7 }));
    }
    let extra = '';
    if (colorBy === 'cell_line') {
      D.cellLines.forEach((name, k) => traces.push(trace(name, sel.filter(i => A.cl[i] === k), A, dot(CL_COL[k]))));
    } else if (colorBy === 'dose') {
      DOSE_LABEL.forEach((name, k) => traces.push(trace(name, sel.filter(i => A.dose[i] === k), A, dot(DOSE_COL[k]))));
    } else if (colorBy === 'compound') {
      if (drug >= 0) traces.push(trace(D.drugs[drug].name, sel, A, dot(compoundColor(drug))));
      else {
        // 188 compounds: one hue each, no legend; hover a point for its name
        const stops = ALPHA.map((d, r) => [r / (ND - 1), compoundColor(d)]);
        traces.push(trace(ND + ' compounds', sel, A, {
          size, opacity: 0.7, color: sel.map(i => RANK[A.drug[i]]), colorscale: stops, cmin: 0, cmax: ND - 1,
        }));
      }
    } else {
      // gene: the filtered cells in light gray, the sampled ones among them colored by expression
      const gene = AG[state.gene];
      traces.push(trace('Treated cells', sel, A, { size: Math.min(size, 3), color: '#EBEBEB', opacity: 0.7 }));
      const smp = [];
      for (let i = 0; i < N; i++) if (pass(C, i)) smp.push(i);
      smp.sort((a, b) => GD.expr[a] - GD.expr[b]);
      const ex = smp.map(i => GD.expr[i]);
      const t = trace(gene + ' (sampled cells)', smp, C, {
        size: 7, line: { color: '#555', width: 0.5 }, color: ex, colorscale: BLUES, cmin: 0, cmax: Math.max(1, ex.reduce((m, v) => Math.max(m, v), 0)),
        colorbar: { title: { text: gene, side: 'right' }, thickness: 12, len: 0.45, y: 0.3, x: 1.01 },
      });
      t.text = t.text.map((s, j) => s + '<br>' + gene + ' ' + ex[j].toFixed(1));
      traces.push(t);
      extra = '; ' + smp.length.toLocaleString() + ' sampled cells colored by ' + gene;
    }

    el('count').textContent = sel.length.toLocaleString() + ' treated cells' + (nVeh ? ', ' + nVeh.toLocaleString() + ' vehicle cells' : '') + ' shown' + extra;
    Plotly.react('umap', traces, {
      margin: { l: 40, r: 10, t: 10, b: 40 },
      xaxis: { title: 'UMAP 1', zeroline: false },
      yaxis: { title: 'UMAP 2', zeroline: false, scaleanchor: 'x' },
      hovermode: 'closest', dragmode: 'pan', uirevision: 'keep',
      legend: { itemsizing: 'constant' },
    }, { responsive: true, scrollZoom: true, displayModeBar: false });

    wireUmapClick();
  }

  function wireUmapClick() {
    // click a cell: the heatmap below switches to that cell's cell line
    const node = el('umap');
    if (!node._wired) {
      node._wired = true;
      node.on('plotly_click', ev => {
        const p = ev.points[0], c = curves[p.curveNumber];
        if (!c) return;
        const k = c[1].cl[c[0][p.pointNumber]];
        if (k !== state.hmCl) set({ hmCl: k });
      });
    }
  }

  // ------------------------------------------------ dose x gene (one drug)
  function renderMatrix() {
    const k = state.hmCl, d = state.hmDrug;
    el('matrixTitle').textContent = D.drugs[d].name + ' in ' + D.cellLines[k] + ': change vs vehicle' +
      '  (click a cell in the UMAP to switch cell line; pick a Compound above to switch drug)';
    el('geneInput').value = AG[state.gene];
    const have = { x: [], y: [], c: [], cd: [] }, none = { x: [], y: [], cd: [] };
    const fSel = featOf.has(state.gene) ? featOf.get(state.gene) : -1;
    const XS = -1.6; // column of a selected gene that is not featured
    if (fSel < 0) {
      for (let s = 0; s < 4; s++) {
        const gv = chg(k, d, s), n = D.nCells[k][d][s], t = gv != null ? have : none;
        t.x.push(XS); t.y.push(s); t.cd.push([AG[state.gene], DOSE_LABEL[s], gv != null ? signed(gv) : '', n]);
        if (gv != null) have.c.push(gv);
      }
    }
    for (let s = 0; s < 4; s++) {
      const v = D.change[k][d][s], n = D.nCells[k][d][s];
      for (let g = 0; g < G; g++) {
        const t = v ? have : none;
        t.x.push(g); t.y.push(s);
        t.cd.push([D.genes[g], DOSE_LABEL[s], v ? signed(v[g]) : '', n]);
        if (v) have.c.push(v[g]);
      }
    }
    const traces = [{
      type: 'scatter', mode: 'markers', x: have.x, y: have.y, customdata: have.cd,
      marker: {
        size: 17, color: have.c, colorscale: RDBU, cmin: -cMax, cmax: cMax, line: { color: '#999', width: 0.6 },
        colorbar: { title: { text: 'down / up', side: 'right' }, thickness: 10, len: 1.1, tickvals: [-cMax, 0, cMax], ticktext: [signed(-cMax), '0', signed(cMax)] },
      },
      hovertemplate: '<b>%{customdata[0]}</b> · %{customdata[1]}<br>change %{customdata[2]}<br>%{customdata[3]} cells<extra></extra>',
    }, {
      type: 'scatter', mode: 'markers', x: none.x, y: none.y, customdata: none.cd,
      marker: { symbol: 'circle-open', size: 17, color: '#bbb' },
      hovertemplate: '<b>%{customdata[0]}</b> · %{customdata[1]}<br>too few cells (%{customdata[3]})<extra></extra>',
    }];
    Plotly.react('matrix', traces, {
      font: FONT, margin: { l: 64, r: 70, t: 4, b: 76 }, showlegend: false, hovermode: 'closest',
      xaxis: Object.assign({}, AXIS, {
        showline: false, range: [fSel < 0 ? XS - 0.7 : -0.7, G - 0.3], tickangle: -50,
        tickvals: (fSel < 0 ? [XS] : []).concat(range(0, G)),
        ticktext: (fSel < 0 ? ['<b>' + AG[state.gene] + '</b>'] : []).concat(D.genes.map((t, g) => (g === fSel ? '<b>' + t + '</b>' : t))),
      }),
      yaxis: Object.assign({}, AXIS, {
        showline: false, range: [3.6, -0.6], tickvals: range(0, 4),
        ticktext: DOSE_LABEL.map((t, s) => (s === state.hmDose ? '<b>' + t + '</b>' : t)), tickfont: { size: 13 },
      }),
      shapes: [{ type: 'rect', x0: (fSel < 0 ? XS : fSel) - 0.5, x1: (fSel < 0 ? XS : fSel) + 0.5, yref: 'paper', y0: 0, y1: 1, fillcolor: GREY, line: { width: 0 }, layer: 'below' }],
    }, { displayModeBar: false, responsive: true });
    const node = el('matrix');
    if (!node._wired) {
      node._wired = true;
      node.on('plotly_click', ev => {
        const p = ev.points[0];
        if (p.x < 0) set({ hmDose: p.y }); else selectGene(FEAT[p.x], { hmDose: p.y });
      });
    }
  }

  // ------------------------------------------------------------------ wiring
  function render() {
    updateComparisonControls();
    el('fCellLine').value = state.cl; el('fCompound').value = state.drug; el('fDose').value = state.dose;
    el('showVehicle').checked = state.vehicle;
    renderUmap();
    renderMatrix();
  }

  function fillSelect(id, items, key) {
    el(id).innerHTML = '<option value="-1">All</option>' + items.map(([v, t]) => '<option value="' + v + '">' + t + '</option>').join('');
    el(id).addEventListener('change', () => set({ [key]: +el(id).value }));
  }
  fillSelect('fCellLine', D.cellLines.map((t, i) => [i, t]), 'cl');
  fillSelect('fCompound', ALPHA.map(d => [d, D.drugs[d].name]), 'drug');
  fillSelect('fDose', DOSE_LABEL.map((t, i) => [i, t]), 'dose');
  el('colorBy').addEventListener('change', () => set({ colorBy: el('colorBy').value }));
  el('showVehicle').addEventListener('change', () => set({ vehicle: el('showVehicle').checked }));

  el('addCondition').addEventListener('click', () => {
    const condition = exactCondition();
    if (el('addCondition').disabled || !condition) return;
    const color = CONDITION_COLOR.find(candidate => conditions.every(layer => layer.color !== candidate));
    conditions.push({ ...condition, color });
    redrawComparison(true);
  });
  el('clearConditions').addEventListener('click', () => {
    conditions.length = 0;
    redrawComparison(true);
  });
  el('comparisonLayout').addEventListener('change', () => {
    comparisonRevision++;
    if (GD) renderUmap();
  });

  el('geneList').innerHTML = AG.slice().sort().map(g => '<option value="' + g + '">').join('');
  const geneIdx = new Map(AG.map((g, k) => [g.toUpperCase(), k]));
  function searchGene() {
    const q = el('geneInput').value.trim().toUpperCase();
    const i = geneIdx.has(q) ? geneIdx.get(q) : -1;
    el('geneMsg').textContent = i < 0 && q ? q + ' not found (only genes detected in ≥' + Math.round(D.info.geneMinFrac * 100) + '% of cells are included)' : '';
    if (i >= 0) selectGene(i);
  }
  el('geneBtn').addEventListener('click', searchGene);
  el('geneInput').addEventListener('keydown', ev => { if (ev.key === 'Enter') searchGene(); });

  el('foot').innerHTML =
    NA.toLocaleString() + ' cells (24 h) on the UMAP; ' + D.info.cellsShown.toLocaleString() + ' sampled cells carry gene expression. ' +
    AG.length.toLocaleString() + ' genes searchable (detected in ≥' + Math.round(D.info.geneMinFrac * 100) + '% of cells); the heatmap shows ' + G +
    ' featured genes plus the selected one (click a dot to pick its gene). ' + D.info.layout + '.' +
    ' · Data: sci-Plex 3, Srivatsan et al., <i>Science</i> 2020, ' +
    '<a href="https://doi.org/10.1126/science.aax6234">doi:10.1126/science.aax6234</a>; ' +
    '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150378">GEO GSM4150378</a>.';

  pickDefaults();
  loadGene(state.gene).then(gd => { GD = gd; render(); },
    () => { el('geneMsg').textContent = 'could not load gene data: data/genes/ is missing'; });
})();

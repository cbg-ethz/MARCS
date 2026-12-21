// 04_query_kewan_app.js — run in the page https://drmz.shinyapps.io/mds_latent/ (Kewan et al. 2023 web classifier).
// For each distinct 39-feature genomic profile, select the features, press "Classify", and read the two bar charts the app
// returns: random-forest vote share for Cluster-1..Cluster-14 (top right) and for Group-5..Group-1 (bottom right).
// Bar heights are measured from the PNG on a canvas; the vote shares sum to 1, so share_k = height_k / sum(heights).
// The x position of each category is derived from the x-axis line of each panel (ggplot discrete axis: n categories
// spanning n + 0.2 units with 0.6-unit expansion on each side).
window.getPix = async function () {
  const img = document.querySelector('#rf_results img');
  const im = new Image(); im.src = img.src; await im.decode();
  const c = document.createElement('canvas'); c.width = im.naturalWidth; c.height = im.naturalHeight;
  const ctx = c.getContext('2d'); ctx.drawImage(im, 0, 0);
  return ctx.getImageData(0, 0, c.width, c.height);
};
window.parsePanel = function (d, top, ncat) {
  const W = d.width, H = d.height, p = d.data; const px = (x, y) => { const i = (y * W + x) * 4; return [p[i], p[i + 1], p[i + 2]]; };
  const y0 = top ? 0 : Math.floor(H / 2), y1 = top ? Math.floor(H / 2) : H, xs = Math.floor(W * 0.5);
  let best = null;
  for (let y = y0; y < y1; y++) {
    let run = 0, maxrun = 0, start = -1, bs = -1;
    for (let x = xs; x < W; x++) { const [r, g, b] = px(x, y); if (r < 80 && g < 80 && b < 80) { if (run == 0) start = x; run++; if (run > maxrun) { maxrun = run; bs = start; } } else run = 0; }
    if (!best || maxrun > best.len) best = { y, len: maxrun, x0: bs };
  }
  const ax = best, w = ax.len / (ncat + 0.2), h = new Array(ncat).fill(0);
  for (let k = 0; k < ncat; k++) {
    const cx = Math.round(ax.x0 + (k + 0.6) * w); let t = -1, b2 = -1;
    for (let y = y0; y < ax.y - 1; y++) { const [r, g, b] = px(cx, y); if (r + g + b < 720) { if (t < 0) t = y; b2 = y; } }
    h[k] = t < 0 ? 0 : (b2 - t + 1);
  }
  const s = h.reduce((a, b) => a + b, 0);
  return { axis: [ax.y, ax.x0, ax.len, W, H], h, prob: h.map(v => s ? +(v / s).toFixed(4) : 0) };
};
window.classify = async function (feats) {
  const s = document.getElementById('var').selectize;
  const img0 = document.querySelector('#rf_results img'); const old = img0 ? img0.src : null;
  s.setValue(feats, true); Shiny.setInputValue('var', feats.length ? feats : null);
  await new Promise(r => setTimeout(r, 200));
  // completion = Shiny delivers a new value for output 'rf_results' (event), then the <img> is swapped in the DOM
  const got = new Promise(res => { const f = e => { if (e.name === 'rf_results') { $(document).off('shiny:value', f); res(true); } };
    $(document).on('shiny:value', f); setTimeout(() => { $(document).off('shiny:value', f); res(false); }, 60000); });
  document.getElementById('predict_rf').click();
  const ok = await got; if (!ok) throw new Error('timeout');
  const t0 = Date.now(); let same = false;
  while (true) {
    await new Promise(r => setTimeout(r, 100)); const im = document.querySelector('#rf_results img');
    if (im && im.src !== old) break;
    if (Date.now() - t0 > 1500) { same = true; break; }   // identical image to the previous profile
  }
  const d = await getPix();
  const tp = parsePanel(d, true, 14), bt = parsePanel(d, false, 5);
  return { cl: tp.prob, gr: bt.prob, hc: tp.h, hg: bt.h, ax: tp.axis, same };
};
// batch runner: results accumulate in window.kres (profile string -> result); features separated by '|'
window.runProfiles = function (profiles) {
  window.kres = window.kres || {}; window.kdone = false; window.kerr = [];
  (async () => {
    for (const pr of profiles) {
      if (window.kres[pr]) continue;
      try { window.kres[pr] = await classify(pr === '' ? [] : pr.split('|')); } catch (e) { window.kerr.push([pr, String(e)]); }
    }
    window.kdone = true;
  })();
  return 'started';
};

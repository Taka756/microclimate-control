'use strict';

/* ================= Параметры модели ================= */
const M = {
  V: 150,          
  CT: 2.0e6,      
  UA: 60,         
  QINF: 0.005,     
  RHOCP: 1206,     
  PMAX: 4000,      
  G_CO2: 5e-6,     
  CO2_OUT: 420,    
  M_H2O: 0.0139,   
  HUM_MAX: 0.40,   
  HUM_WH: 0.72,   
  DT: 30,          
  T_SETBACK: 16,  
  DAYS: 3
};
const STEPS_PER_DAY = 86400 / M.DT;

/* ================= Вспомогательные функции ================= */
function xsat(T) {                       // плотность насыщенного пара, г/м3 (формула Магнуса)
  const es = 6.112 * Math.exp(17.62 * T / (243.12 + T));
  return 216.7 * es / (T + 273.15);
}
function occBase(h) {                    
  if (h >= 8.5 && h < 9) return 2;
  if (h >= 9 && h < 12) return 6;
  if (h >= 12 && h < 13) return 3;
  if (h >= 13 && h < 17.5) return 6;
  if (h >= 17.5 && h < 18.5) return 2;
  return 0;
}
const solar = h => (h >= 8 && h <= 17) ? 300 * Math.max(0, Math.sin(Math.PI * (h - 8) / 9)) : 0;
const toutAt = (h, base) => base + 4 * Math.sin(2 * Math.PI * (h - 9) / 24);
const clamp = (x, lo, hi) => Math.min(Math.max(x, lo), hi);

function makeRng(seed) {                 
  let s = seed >>> 0;
  const uni = () => {
    s = (s + 0x6D2B79F5) >>> 0;
    let t = s;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  return (sigma) => sigma * Math.sqrt(-2 * Math.log(uni() + 1e-12)) * Math.cos(2 * Math.PI * uni());
}

/* ================= Моделирование ================= */
/* mode: 'A' — термостат, приток 30 л/с; 'B' — термостат, приток 70 л/с; 'C' — интеллектуальная */
function simulate(mode, p) {
  const noise = makeRng(mode.charCodeAt(0) * 101);
  let T = 17, C = 450, X = 3.0;
  let Tf = T, Cf = C, RHf = 0;
  let heatOn = false, humOn = false, I = 0;
  let P = 0, Q = 0, H = 0, sp = p.tsp;
  const N = STEPS_PER_DAY;
  const L = {};
  ['h','T','C','RH','P','Q','H','n','sp','Tf','Cf','RHf','To'].forEach(k => L[k] = new Float32Array(N));
  const kStart = (M.DAYS - 1) * N;

  for (let k = 0; k < M.DAYS * N; k++) {
    const t = k * M.DT, h = (t / 3600) % 24;
    const n = Math.round(occBase(h) * p.peak / 6);
    const To = toutAt(h, p.tout);
    const Xo = 0.7 * xsat(To);

    if (k % 2 === 0) {                                  
      const Tm = T + noise(0.1);
      const Cm = C + noise(15);
      const RHm = 100 * X / xsat(T) + noise(0.7);
      if (k === 0) { Tf = Tm; Cf = Cm; RHf = RHm; }
      Tf += 0.3 * (Tm - Tf); Cf += 0.3 * (Cm - Cf); RHf += 0.3 * (RHm - RHf);

      if (mode === 'A' || mode === 'B') {
        if (Tm < p.tsp - 0.5) heatOn = true;
        if (Tm > p.tsp + 0.5) heatOn = false;
        P = heatOn ? M.PMAX : 0;
        const q = mode === 'A' ? 0.03 : 0.07;
        Q = (h >= 7 && h < 19) ? q : 0;
        H = 0; sp = p.tsp;
      } else {
        sp = (h >= 7 && h < 18.5) ? p.tsp : M.T_SETBACK;
        const e = sp - Tf, Kp = 1500, Ti = 3000;
        const u = Kp * e + I;
        const Pn = clamp(u, 0, M.PMAX);
        if (!(Pn !== u && Math.sign(e) === Math.sign(u - Pn))) I += Kp / Ti * e * 2 * M.DT;
        P = Pn;
        Q = n > 0 ? clamp(0.004 * n + 0.000225 * (Cf - 700), 0.01, 0.10) : 0;
        if (n > 0) {
          if (RHf < 35) humOn = true;
          if (RHf > 42) humOn = false;
        } else humOn = false;
        H = humOn ? M.HUM_MAX : 0;
      }
    }

    // физика объекта (метод Эйлера)
    const gains = n * 100 + (n > 0 ? 300 : 0) + solar(h);
    const Qtot = Q + M.QINF;
    const dT = (P + gains - M.UA * (T - To) - M.RHOCP * Qtot * (T - To)) / M.CT;
    const dC = (n * M.G_CO2 / M.V) * 1e6 - Qtot / M.V * (C - M.CO2_OUT);
    const dX = (Qtot * (Xo - X) + n * M.M_H2O + H) / M.V;
    T += dT * M.DT; C += dC * M.DT; X += dX * M.DT;
    X = Math.min(X, xsat(T) * 0.95);

    if (k >= kStart) {
      const i = k - kStart;
      L.h[i] = h; L.T[i] = T; L.C[i] = C; L.RH[i] = 100 * X / xsat(T);
      L.P[i] = P; L.Q[i] = Q; L.H[i] = H; L.n[i] = n; L.sp[i] = sp;
      L.Tf[i] = Tf; L.Cf[i] = Cf; L.RHf[i] = RHf; L.To[i] = To;
    }
  }
  return L;
}

function metrics(L) {
  let occ = 0, okT = 0, okC = 0, okR = 0, okAll = 0, cMax = 0, eHeat = 0, eHum = 0;
  for (let i = 0; i < STEPS_PER_DAY; i++) {
    cMax = Math.max(cMax, L.C[i]);
    eHeat += L.P[i] * M.DT / 3.6e6;
    eHum += L.H[i] * M.DT * M.HUM_WH / 1000;
    if (L.n[i] > 0) {
      occ++;
      const a = L.T[i] >= 20 && L.T[i] <= 22;
      const b = L.C[i] <= 1000;
      const c = L.RH[i] >= 30 && L.RH[i] <= 60;
      if (a) okT++; if (b) okC++; if (c) okR++;
      if (a && b && c) okAll++;
    }
  }
  const pc = x => occ ? 100 * x / occ : 0;
  return { T: pc(okT), C: pc(okC), R: pc(okR), all: pc(okAll), cMax, eHeat, eHum, eTot: eHeat + eHum };
}

/* ================= Графики на canvas ================= */
const COLORS = { A: '#7d858a', B: '#d9822b', C: '#0b6e8a' };
const PAD = { l: 46, r: 12, t: 8, b: 24 };
let state = { runs: {}, show: { A: true, B: true, C: true }, minute: 600 };

function drawChart(canvas, o) {
  const dpr = window.devicePixelRatio || 1;
  const w = canvas.clientWidth, h = canvas.clientHeight;
  canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
  const c = canvas.getContext('2d');
  c.setTransform(dpr, 0, 0, dpr, 0, 0);
  c.clearRect(0, 0, w, h);
  const pw = w - PAD.l - PAD.r, ph = h - PAD.t - PAD.b;
  const X = hh => PAD.l + hh / 24 * pw;
  const Y = v => PAD.t + (1 - (v - o.min) / (o.max - o.min)) * ph;


  c.font = '12px "Segoe UI", system-ui, sans-serif';
  c.textBaseline = 'middle'; c.lineWidth = 1;
  // горизонтальная сетка и подписи оси Y
  c.textAlign = 'right'; c.fillStyle = '#5d6f73'; c.strokeStyle = '#e1e8e7';
  for (let i = 0; i <= 4; i++) {
    const v = o.min + (o.max - o.min) * i / 4, y = Y(v);
    c.beginPath(); c.moveTo(PAD.l, y); c.lineTo(PAD.l + pw, y); c.stroke();
    c.fillText(Math.round(v), PAD.l - 6, y);
  }
  // ось X
  c.textAlign = 'center'; c.textBaseline = 'top';
  for (let hh = 0; hh <= 24; hh += 3) {
    const x = X(hh);
    c.strokeStyle = '#eef2f1'; c.beginPath(); c.moveTo(x, PAD.t); c.lineTo(x, PAD.t + ph); c.stroke();
    c.fillStyle = '#5d6f73'; c.fillText(hh + ':00', x, PAD.t + ph + 6);
  }
  // линия-ограничение
  if (o.limit) {
    c.strokeStyle = '#c0392b'; c.setLineDash([6, 4]); c.beginPath();
    c.moveTo(PAD.l, Y(o.limit)); c.lineTo(PAD.l + pw, Y(o.limit)); c.stroke(); c.setLineDash([]);
  }
  // кривые
  c.save();
  c.beginPath(); c.rect(PAD.l, PAD.t, pw, ph); c.clip();
  c.lineJoin = 'round'; c.lineWidth = 2;
  ['A', 'B', 'C'].forEach(m => {
    if (!state.show[m] || !state.runs[m] || (o.only && !o.only.includes(m))) return;
    const L = state.runs[m], d = L[o.key];
    c.strokeStyle = COLORS[m]; c.lineWidth = m === 'C' ? 2.4 : 1.6;
    c.beginPath();
    for (let i = 0; i < STEPS_PER_DAY; i += 2) {
      const x = X(i * M.DT / 3600), y = Y(d[i] * (o.scale || 1));
      i === 0 ? c.moveTo(x, y) : c.lineTo(x, y);
    }
    c.stroke();
  });
  c.restore();
  // маркер времени
  const xt = X(state.minute / 60);
  c.strokeStyle = '#1c2b2f'; c.lineWidth = 1.2;
  c.beginPath(); c.moveTo(xt, PAD.t); c.lineTo(xt, PAD.t + ph); c.stroke();
}

function chartConfigs() {
  let cMax = 1200;
  ['A', 'B', 'C'].forEach(m => {
    if (state.show[m] && state.runs[m]) for (let i = 0; i < STEPS_PER_DAY; i += 10) cMax = Math.max(cMax, state.runs[m].C[i]);
  });
  cMax = Math.ceil((cMax + 50) / 200) * 200;
  return [
    { id: 'c-temp', key: 'T', min: 12, max: 26, band: [20, 22] },
    { id: 'c-co2', key: 'C', min: 400, max: cMax, limit: 1000 },
    { id: 'c-rh', key: 'RH', min: 0, max: 70, band: [30, 60] },
    { id: 'c-q', key: 'Q', min: 0, max: 80, scale: 1000 }
  ];
}

function drawAll() {
  chartConfigs().forEach(cfg => {
    const cv = document.getElementById(cfg.id);
    drawChartWithBand(cv, cfg);
  });
}
function drawChartWithBand(canvas, cfg) {
  // сначала сама диаграмма, затем зелёная зона под линиями — через композитинг
  drawChart(canvas, { ...cfg, band: null });
  if (cfg.band) {
    const c = canvas.getContext('2d');
    const w = canvas.clientWidth, h = canvas.clientHeight;
    const pw = w - PAD.l - PAD.r, ph = h - PAD.t - PAD.b;
    const Y = v => PAD.t + (1 - (v - cfg.min) / (cfg.max - cfg.min)) * ph;
    c.save();
    c.globalCompositeOperation = 'destination-over';
    c.fillStyle = '#dcefe2';
    c.fillRect(PAD.l, Y(cfg.band[1]), pw, Y(cfg.band[0]) - Y(cfg.band[1]));
    c.restore();
  }
}

/* ================= Схема системы и таблица ================= */
const fmt = (x, d = 1) => x.toLocaleString('ru-RU', { minimumFractionDigits: d, maximumFractionDigits: d });
const hhmm = min => String(Math.floor(min / 60)).padStart(2, '0') + ':' + String(min % 60).padStart(2, '0');

function updateScheme() {
  const L = state.runs.C; if (!L) return;
  const i = Math.min(STEPS_PER_DAY - 1, Math.round(state.minute * 60 / M.DT));
  const q = L.Q[i] * 1000;
  document.getElementById('time-v').textContent = hhmm(state.minute);
  document.getElementById('s-obj').innerHTML =
    `Людей: ${L.n[i]}<br>T = ${fmt(L.T[i])} °C<br>φ = ${fmt(L.RH[i], 0)} %<br>CO₂ = ${fmt(L.C[i], 0)} ppm`;
  document.getElementById('s-sen').innerHTML =
    `T = ${fmt(L.Tf[i])} °C<br>φ = ${fmt(L.RHf[i], 0)} %<br>CO₂ = ${fmt(L.Cf[i], 0)} ppm<br>Снаружи ${fmt(L.To[i])} °C`;
  document.getElementById('s-ctl').innerHTML =
    `Уставка ${fmt(L.sp[i], 1)} °C<br>ПИ-регулятор: ${fmt(L.P[i] / 1000, 2)} кВт<br>Вентиляция: ${fmt(q, 0)} л/с`;
  document.getElementById('s-act').innerHTML =
    `Нагреватель ${fmt(L.P[i] / 1000, 2)} кВт<br>Вентилятор ${fmt(q, 0)} л/с<br>Увлажнитель: ${L.H[i] > 0 ? 'включён' : 'выключен'}`;
  document.getElementById('s-mod').innerHTML =
    `Шаг ${M.DT} с<br>Расчёт ${M.DAYS} суток<br>Метод Эйлера`;
}

function updateTable() {
  const m = {};
  ['A', 'B', 'C'].forEach(k => m[k] = metrics(state.runs[k]));
  const pct = x => fmt(x, 0);
  const rows = [
    ['Температура 20–22 °C, % времени', 'T', pct, 'hi'],
    ['CO₂ не выше 1000 ppm, % времени', 'C', pct, 'hi'],
    ['Влажность 30–60 %, % времени', 'R', pct, 'hi'],
    ['Все параметры в норме, % времени', 'all', pct, 'hi'],
    ['Максимум CO₂, ppm', 'cMax', x => fmt(x, 0), 'lo'],
    ['Энергия на нагрев, кВт·ч', 'eHeat', x => fmt(x, 1), null],
    ['Энергия на увлажнение, кВт·ч', 'eHum', x => fmt(x, 1), null],
    ['Всего энергии, кВт·ч', 'eTot', x => fmt(x, 1), null]
  ];
  const tb = document.querySelector('#metrics tbody');
  tb.innerHTML = '';
  rows.forEach(([label, key, f, better]) => {
    const tr = document.createElement('tr');
    let best = null;
    if (better) {
      const vals = ['A', 'B', 'C'].map(k => m[k][key]);
      best = better === 'hi' ? Math.max(...vals) : Math.min(...vals);
    }
    tr.innerHTML = `<td>${label}</td>` + ['A', 'B', 'C'].map(k => {
      const good = better && Math.abs(m[k][key] - best) < 1e-9 && (better === 'lo' || best > 0);
      return `<td class="${good ? 'good' : ''}">${f(m[k][key])}</td>`;
    }).join('');
    tb.appendChild(tr);
  });
  const s = document.getElementById('saving');
  const save = 100 * (m.B.eTot - m.C.eTot) / m.B.eTot;
  s.textContent = m.B.T < 95
    ? `В этих условиях система Б не может удержать температуру: мощности нагревателя (4 кВт) не хватает. Сравнение энергии с ней некорректно.`
    : save >= 0
      ? `При одинаковом качестве воздуха система В расходует на ${fmt(save, 0)} % меньше энергии, чем система Б.`
      : `В этих условиях система В расходует на ${fmt(-save, 0)} % больше энергии, чем система Б, но поддерживает влажность.`;
}

/* ================= Управление ================= */
function params() {
  return {
    tout: +document.getElementById('tout').value,
    tsp: +document.getElementById('tsp').value,
    peak: +document.getElementById('peak').value
  };
}
function recompute() {
  const p = params();
  document.getElementById('tout-v').textContent = (p.tout > 0 ? '+' : '') + p.tout + ' °C';
  document.getElementById('tsp-v').textContent = fmt(p.tsp, 1) + ' °C';
  document.getElementById('peak-v').textContent = p.peak;
  ['A', 'B', 'C'].forEach(m => state.runs[m] = simulate(m, p));
  drawAll(); updateScheme(); updateTable();
}
function setMinute(min) {
  state.minute = clamp(Math.round(min / 5) * 5, 0, 1435);
  document.getElementById('time').value = state.minute;
  drawAll(); updateScheme();
}

['tout', 'tsp', 'peak'].forEach(id => document.getElementById(id).addEventListener('input', recompute));
document.getElementById('time').addEventListener('input', e => setMinute(+e.target.value));
['A', 'B', 'C'].forEach(m => {
  document.getElementById('show-' + m.toLowerCase().replace('а','a')).addEventListener('change', e => {
    state.show[m] = e.target.checked; drawAll();
  });
});

// выбор времени щелчком/перетаскиванием по графику
document.querySelectorAll('canvas').forEach(cv => {
  const pick = ev => {
    const r = cv.getBoundingClientRect();
    const f = (ev.clientX - r.left - PAD.l) / (r.width - PAD.l - PAD.r);
    setMinute(clamp(f, 0, 1) * 1440);
  };
  let down = false;
  cv.addEventListener('pointerdown', ev => { down = true; cv.setPointerCapture(ev.pointerId); pick(ev); });
  cv.addEventListener('pointermove', ev => { if (down) pick(ev); });
  cv.addEventListener('pointerup', () => { down = false; });
  cv.addEventListener('pointercancel', () => { down = false; });
});

let resizeTimer;
window.addEventListener('resize', () => { clearTimeout(resizeTimer); resizeTimer = setTimeout(drawAll, 100); });

recompute();

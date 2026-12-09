const { tTwoTailP, fPval, chi2Pval } = require('./dist');

function dot(a, b) {
  return a.reduce((sum, v, i) => sum + v * b[i], 0);
}

// 对列做两次正交化，避免构造 n × n 投影矩阵。
function qr(columns, reference = columns) {
  const q = [];
  const r = columns.map(() => columns.map(() => 0));
  columns.forEach((column, j) => {
    const remainder = column.slice();
    for (let pass = 0; pass < 2; pass++) {
      q.forEach((basis, i) => {
        const weight = dot(basis, remainder);
        r[i][j] += weight;
        for (let k = 0; k < remainder.length; k++) remainder[k] -= weight * basis[k];
      });
    }
    const norm = Math.sqrt(dot(remainder, remainder));
    if (!(norm > 1e-10 * Math.sqrt(dot(reference[j], reference[j])))) {
      throw Error('模型无法识别，请检查常量列、共线变量及工具变量的相关性。');
    }
    q.push(remainder.map(v => v / norm));
    r[j][j] = norm;
  });
  return { q, r };
}

function project(q, column) {
  const weights = q.map(v => dot(v, column));
  return column.map((_, i) => q.reduce((sum, v, j) => sum + weights[j] * v[i], 0));
}

function solve(r, rhs) {
  const x = rhs.slice();
  for (let i = x.length - 1; i >= 0; i--) {
    for (let j = i + 1; j < x.length; j++) x[i] -= r[i][j] * x[j];
    x[i] /= r[i][i];
  }
  return x;
}

function rss(observed, fitted) {
  return observed.reduce((sum, v, i) => sum + (v - fitted[i]) ** 2, 0);
}

function inv(A) {
  const n = A.length;
  const M = A.map((row, i) => row.concat(Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))));
  for (let col = 0; col < n; col++) {
    let piv = col;
    for (let r = col + 1; r < n; r++) if (Math.abs(M[r][col]) > Math.abs(M[piv][col])) piv = r;
    if (Math.abs(M[piv][col]) < 1e-12) throw Error('矩阵奇异');
    if (piv !== col) { const t = M[col]; M[col] = M[piv]; M[piv] = t; }
    const d = M[col][col];
    for (let j = 0; j < 2 * n; j++) M[col][j] /= d;
    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const f = M[r][col];
      if (!f) continue;
      for (let j = 0; j < 2 * n; j++) M[r][j] -= f * M[col][j];
    }
  }
  return M.map(row => row.slice(n));
}

function matMul(A, B) {
  const n = A.length, k = B.length, m = B[0].length;
  const C = Array.from({ length: n }, () => new Array(m).fill(0));
  for (let i = 0; i < n; i++) {
    for (let p = 0; p < k; p++) {
      const a = A[i][p];
      if (!a) continue;
      for (let j = 0; j < m; j++) C[i][j] += a * B[p][j];
    }
  }
  return C;
}

// rows/header/roles 已按同一有效样本与列顺序对齐。
// options: { seType: 'normal' | 'robust' | 'cluster', clusters: string[] }
function fitIV(rows, header, roles, options = {}) {
  const indices = role => roles.map((v, i) => v === role ? i : -1).filter(i => i >= 0);
  const yIdx = indices(1), endogenous = indices(2), controls = indices(3), instruments = indices(4);
  if (yIdx.length !== 1 || !endogenous.length) throw Error('请选择一个因变量和至少一个内生变量。');
  if (instruments.length < endogenous.length) throw Error('排除工具变量数须至少等于内生变量数。');
  const n = rows.length;
  const dfFirst = n - controls.length - instruments.length - 1;
  if (dfFirst <= 0) throw Error('有效样本不足，第一阶段需要正的残差自由度。');

  const col = j => rows.map(row => row[j]);
  const y = col(yIdx[0]);
  const base = [rows.map(() => 1), ...controls.map(col)];
  const x = [...base, ...endogenous.map(col)];
  const z = [...base, ...instruments.map(col)];
  const k = x.length;
  const df = n - k;
  if (df <= 0) throw Error('有效样本不足，第二阶段需要正的残差自由度。');

  const basis = qr(z).q;
  const fitted = x.map((v, i) => i < base.length ? v : project(basis, v));
  const { q, r } = qr(fitted, x);
  const beta = solve(r, q.map(v => dot(v, y)));
  const structuralFit = y.map((_, i) => x.reduce((sum, v, j) => sum + v[i] * beta[j], 0));
  const resid = y.map((v, i) => v - structuralFit[i]);
  const sse = resid.reduce((s, e) => s + e * e, 0);
  const variance = sse / df;

  // (Xhat' Xhat)^(-1) = R^(-1) R^(-T)
  const Rinv = x.map((_, i) => solve(r, x.map((_, j) => Number(i === j)))); // columns of R^(-1)
  const XtXinv = Array.from({ length: k }, (_, a) =>
    Array.from({ length: k }, (_, b) => Rinv.reduce((s, c) => s + c[a] * c[b], 0)));

  const seType = options.seType || 'normal';
  const clusters = options.clusters;
  let cov = XtXinv.map(row => row.map(v => v * variance));
  let infDf = df;
  let clusterCount = 0;

  if (seType === 'robust') {
    const meat = Array.from({ length: k }, () => new Array(k).fill(0));
    for (let i = 0; i < n; i++) {
      const e2 = resid[i] * resid[i];
      for (let a = 0; a < k; a++) {
        for (let b = 0; b < k; b++) meat[a][b] += e2 * fitted[a][i] * fitted[b][i];
      }
    }
    const adj = n / df;
    cov = matMul(matMul(XtXinv, meat), XtXinv).map(row => row.map(v => v * adj));
  } else if (seType === 'cluster' && Array.isArray(clusters) && clusters.length === n) {
    const map = new Map();
    clusters.forEach((c, i) => {
      const key = String(c == null ? '' : c).trim();
      if (!map.has(key)) map.set(key, []);
      map.get(key).push(i);
    });
    clusterCount = map.size;
    if (clusterCount < 2) throw Error('聚类标准误至少需要 2 个不同的聚类组。');
    const meat = Array.from({ length: k }, () => new Array(k).fill(0));
    map.forEach(idxs => {
      const u = new Array(k).fill(0);
      idxs.forEach(i => {
        for (let a = 0; a < k; a++) u[a] += fitted[a][i] * resid[i];
      });
      for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) meat[a][b] += u[a] * u[b];
    });
    const adj = (clusterCount / (clusterCount - 1)) * ((n - 1) / df);
    cov = matMul(matMul(XtXinv, meat), XtXinv).map(row => row.map(v => v * adj));
    infDf = clusterCount - 1;
  }

  const names = ['常数项', ...controls.concat(endogenous).map(i => header[i])];
  const coefficients = beta.map((value, i) => {
    const se = Math.sqrt(Math.max(0, cov[i][i]));
    return { name: names[i], value, se, p: se > 0 ? tTwoTailP(Math.abs(value / se), infDf) : null };
  });

  const first = endogenous.map((j, i) => {
    const v = x[base.length + i];
    const unrestricted = rss(v, fitted[base.length + i]);
    const restricted = rss(v, project(basis.slice(0, base.length), v));
    const f = unrestricted === 0 ? Infinity :
      Math.max(0, restricted - unrestricted) / instruments.length / (unrestricted / dfFirst);
    return { name: header[j], f };
  });

  // 过度识别检验：Sargan 检验 & 稳健 Hansen J 检验（当排除工具变量数 > 内生变量数）
  const overidDf = instruments.length - endogenous.length;
  let overid = { exact: true, df: 0, sargan: null, sarganP: null, hansenJ: null, hansenP: null };
  if (overidDf > 0 && sse > 0) {
    const projE = project(basis, resid);
    const projNorm2 = dot(projE, projE);
    const sargan = Math.max(0, n * (projNorm2 / sse));
    const sarganP = chi2Pval(sargan, overidDf);

    let hansenJ = null, hansenP = null;
    try {
      const m = z.length;
      const gVec = z.map(colZ => [dot(colZ, resid)]);
      const S = Array.from({ length: m }, () => new Array(m).fill(0));
      if (seType === 'cluster' && Array.isArray(clusters) && clusters.length === n) {
        const map = new Map();
        clusters.forEach((c, i) => {
          const key = String(c == null ? '' : c).trim();
          if (!map.has(key)) map.set(key, []);
          map.get(key).push(i);
        });
        map.forEach(idxs => {
          const u = new Array(m).fill(0);
          idxs.forEach(i => { for (let a = 0; a < m; a++) u[a] += z[a][i] * resid[i]; });
          for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) S[a][b] += u[a] * u[b];
        });
      } else {
        for (let i = 0; i < n; i++) {
          const e2 = resid[i] * resid[i];
          for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) S[a][b] += e2 * z[a][i] * z[b][i];
        }
      }
      const Sinv = inv(S);
      const gt = [gVec.map(r0 => r0[0])];
      const J = matMul(matMul(gt, Sinv), gVec)[0][0];
      if (Number.isFinite(J) && J >= 0) {
        hansenJ = J;
        hansenP = chi2Pval(J, overidDf);
      }
    } catch (ignore) { /* 权重矩阵奇异时跳过 Hansen J */ }

    overid = { exact: false, df: overidDf, sargan, sarganP, hansenJ, hansenP };
  }

  // Durbin-Wu-Hausman 内生性检验（回归增广 F 检验）
  let endogeneity = null;
  const mEndog = endogenous.length;
  const dfAug = n - k - mEndog;
  if (dfAug > 0) {
    try {
      const vHats = endogenous.map((_, i) => x[base.length + i].map((v, idx) => v - fitted[base.length + i][idx]));
      const qRes = qr(x).q;
      const rssRes = rss(y, project(qRes, y));
      const qAug = qr(x.concat(vHats)).q;
      const rssAug = rss(y, project(qAug, y));
      const fEndog = rssAug > 0 ? Math.max(0, rssRes - rssAug) / mEndog / (rssAug / dfAug) : Infinity;
      const pEndog = Number.isFinite(fEndog) ? fPval(fEndog, mEndog, dfAug) : 0;
      endogeneity = {
        f: fEndog,
        df1: mEndog,
        df2: dfAug,
        p: pEndog,
        endogenous: pEndog < 0.05,
        text: pEndog < 0.05
          ? `Wu–Hausman F(${mEndog}, ${dfAug}) = ${fEndog.toFixed(3)}（p = ${pEndog < 0.0001 ? '<0.0001' : pEndog.toFixed(4)}），拒绝外生性原假设，存在内生性，应使用 2SLS。`
          : `Wu–Hausman F(${mEndog}, ${dfAug}) = ${fEndog.toFixed(3)}（p = ${pEndog.toFixed(4)}），未能在 5% 水平上拒绝外生性原假设。`,
      };
    } catch (ignore) { /* 增广回归奇异时不输出 */ }
  }

  return {
    coefficients,
    first,
    dfFirst,
    df,
    infDf,
    numeratorDf: instruments.length,
    seType,
    clusterCount,
    overid,
    endogeneity,
  };
}

module.exports = { fitIV };

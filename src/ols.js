const { tTwoTailP, tCrit, fPval, chi2Pval } = require('./dist.js');

function transpose(A) {
  const n = A.length, m = A[0].length;
  const T = Array.from({ length: m }, () => new Array(n));
  for (let i = 0; i < n; i++)
    for (let j = 0; j < m; j++)
      T[j][i] = A[i][j];
  return T;
}

function matMul(A, B) {
  const n = A.length, k = B.length, m = B[0].length;
  const C = Array.from({ length: n }, () => new Array(m).fill(0));
  for (let i = 0; i < n; i++) {
    for (let p = 0; p < k; p++) {
      const a = A[i][p];
      if (a === 0) continue;
      const Bp = B[p];
      for (let j = 0; j < m; j++) C[i][j] += a * Bp[j];
    }
  }
  return C;
}

function inv(A) {
  const n = A.length;
  const M = A.map((row, i) => [...row, ...Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))]);
  for (let col = 0; col < n; col++) {
    let piv = col;
    for (let r = col + 1; r < n; r++)
      if (Math.abs(M[r][col]) > Math.abs(M[piv][col])) piv = r;
    if (Math.abs(M[piv][col]) < 1e-12)
      throw new Error('矩阵奇异：可能存在完全共线性或样本量不足');
    [M[col], M[piv]] = [M[piv], M[col]];
    const d = M[col][col];
    for (let j = 0; j < 2 * n; j++) M[col][j] /= d;
    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const f = M[r][col];
      if (f === 0) continue;
      for (let j = 0; j < 2 * n; j++) M[r][j] -= f * M[col][j];
    }
  }
  return M.map(row => row.slice(n));
}

// ============================================================
// VIF（对每个自变量做辅助回归）
// ============================================================
function computeVIF(Xd, hasIntercept) {
  const n = Xd.length;
  const k = Xd[0].length;
  const p = hasIntercept ? k - 1 : k;
  const vifs = [];
  if (p <= 1) {
    for (let j = 0; j < p; j++) vifs.push(1);
    return vifs;
  }
  for (let j = 0; j < p; j++) {
    const colIdx = hasIntercept ? j + 1 : j;
    const yAux = Xd.map(r => r[colIdx]);
    const xAuxCols = [];
    for (let c = 0; c < k; c++) {
      if (c === colIdx) continue;
      xAuxCols.push(Xd.map(r => r[c]));
    }
    const XAux = Xd.map((_, i) => xAuxCols.map(col => col[i]));
    try {
      const XtAux = transpose(XAux);
      const XtXAux = matMul(XtAux, XAux);
      const XtXinvAux = inv(XtXAux);
      const XtyAux = matMul(XtAux, yAux.map(v => [v]));
      const betaAux = matMul(XtXinvAux, XtyAux).map(r => r[0]);
      const yhatAux = XAux.map(row => row.reduce((s, v, i) => s + v * betaAux[i], 0));
      const ybarAux = yAux.reduce((a, b) => a + b, 0) / n;
      let rssAux = 0, tssAux = 0;
      for (let i = 0; i < n; i++) {
        rssAux += (yAux[i] - yhatAux[i]) ** 2;
        tssAux += (yAux[i] - ybarAux) ** 2;
      }
      const r2Aux = 1 - rssAux / tssAux;
      vifs.push(r2Aux >= 1 ? Infinity : 1 / (1 - r2Aux));
    } catch (e) {
      vifs.push(NaN);
    }
  }
  return vifs;
}

// ============================================================
// Breusch-Pagan 异方差检验
// ============================================================
function breuschPagan(resid, Xd) {
  const n = resid.length;
  const k = Xd[0].length;
  const e2 = resid.map(e => e * e);
  try {
    const Xt = transpose(Xd);
    const XtX = matMul(Xt, Xd);
    const XtXinv = inv(XtX);
    const Xty = matMul(Xt, e2.map(v => [v]));
    const beta = matMul(XtXinv, Xty).map(r => r[0]);
    const e2hat = Xd.map(row => row.reduce((s, v, i) => s + v * beta[i], 0));
    const e2bar = e2.reduce((a, b) => a + b, 0) / n;
    let rss = 0, tss = 0;
    for (let i = 0; i < n; i++) {
      rss += (e2[i] - e2hat[i]) ** 2;
      tss += (e2[i] - e2bar) ** 2;
    }
    const r2 = 1 - rss / tss;
    const lm = n * r2;
    const df = k - 1;
    return { lm, df, pval: chi2Pval(lm, df) };
  } catch (e) {
    return null;
  }
}

// ============================================================
// Durbin-Watson
// ============================================================
function durbinWatson(resid) {
  let num = 0, den = 0;
  for (let i = 0; i < resid.length; i++) {
    den += resid[i] ** 2;
    if (i > 0) num += (resid[i] - resid[i - 1]) ** 2;
  }
  return den === 0 ? 0 : num / den;
}

// ============================================================
// Jarque-Bera 正态性检验
// ============================================================
function jarqueBera(resid) {
  const n = resid.length;
  const m = resid.reduce((a, b) => a + b, 0) / n;
  const s2 = resid.reduce((acc, v) => acc + (v - m) ** 2, 0) / n;
  if (s2 === 0) return { jb: 0, pval: 1, skew: 0, kurt: 3 };
  const s = Math.sqrt(s2);
  const S = resid.reduce((acc, v) => acc + ((v - m) / s) ** 3, 0) / n;
  const K = resid.reduce((acc, v) => acc + ((v - m) / s) ** 4, 0) / n;
  const jb = n / 6 * (S * S + (K - 3) ** 2 / 4);
  return { jb, pval: chi2Pval(jb, 2), skew: S, kurt: K };
}

// ============================================================
// 稳健标准误（HC1）
// ============================================================
function robustCovariance(Xd, resid, XtXinv, n, k) {
  const kk = Xd[0].length;
  const meat = Array.from({ length: kk }, () => new Array(kk).fill(0));
  for (let i = 0; i < n; i++) {
    const xi = Xd[i];
    const e2 = resid[i] * resid[i];
    for (let a = 0; a < kk; a++) {
      for (let b = 0; b < kk; b++) {
        meat[a][b] += e2 * xi[a] * xi[b];
      }
    }
  }
  const tmp = matMul(XtXinv, meat);
  const V = matMul(tmp, XtXinv);
  const adj = n / (n - kk);
  return V.map(row=>row.map(v=>v*adj));
}

// ============================================================
// 主回归函数
// ============================================================
function ols(y, X, varNames, hasIntercept) {
  const n = y.length;
  let Xd = X.map(r => [...r]);
  if (hasIntercept) Xd = Xd.map(r => [1, ...r]);
  const k = Xd[0].length;
  if (n <= k) throw new Error(`样本量不足：N=${n}，需要 > ${k} 个观测`);

  const Xt = transpose(Xd);
  const XtX = matMul(Xt, Xd);
  const XtXinv = inv(XtX);
  const Xty = matMul(Xt, y.map(v => [v]));
  const beta = matMul(XtXinv, Xty).map(r => r[0]);

  const yhat = Xd.map(row => row.reduce((s, v, j) => s + v * beta[j], 0));
  const baseline = hasIntercept ? y.reduce((a, b) => a + b, 0) / n : 0;
  let rss = 0, tss = 0;
  for (let i = 0; i < n; i++) {
    rss += (y[i] - yhat[i]) ** 2;
    tss += (y[i] - baseline) ** 2;
  }
  const resid = y.map((v, i) => v - yhat[i]);
  const dfRes = n - k;
  const sigma2 = rss / dfRes;
  const se = XtXinv.map((row, i) => Math.sqrt(sigma2 * row[i]));
  const tstat = beta.map((b, i) => b / se[i]);
  const pval = tstat.map(t => tTwoTailP(Math.abs(t), dfRes));
  const r2 = 1 - rss / tss;
  const interceptDf = hasIntercept ? 1 : 0;
  const adjR2 = 1 - (1 - r2) * (n - interceptDf) / dfRes;

  const dfModel = k - interceptDf;
  const fstat = dfModel > 0 ? ((tss - rss) / dfModel) / (rss / dfRes) : 0;
  const fP = dfModel > 0 ? fPval(fstat, dfModel, dfRes) : 1;

  const tcrit = tCrit(0.05, dfRes);
  const ciLow = beta.map((b, i) => b - tcrit * se[i]);
  const ciHigh = beta.map((b, i) => b + tcrit * se[i]);

  // 稳健标准误
  const covariance = robustCovariance(Xd, resid, XtXinv, n, k);
  const seRobust = covariance.map((row,i)=>Math.sqrt(Math.max(0,row[i])));
  let robustF = NaN;
  try {
    const b = beta.slice(interceptDf);
    const seSlope=seRobust.slice(interceptDf);
    if(dfModel && seSlope.every(v=>Number.isFinite(v) && v>0)){
      const correlation=covariance.slice(interceptDf).map((row,i)=>row.slice(interceptDf).map((v,j)=>v/seSlope[i]/seSlope[j]));
      const z=b.map((v,i)=>[v/seSlope[i]]);
      robustF=matMul(matMul(transpose(z),inv(correlation)),z)[0][0]/dfModel;
    }
  } catch (singular) { /* 约束协方差降秩时联合检验无定义。 */ }
  const robustFP=Number.isFinite(robustF) && robustF>=0 ? fPval(robustF,dfModel,dfRes) : NaN;
  const tRobust = beta.map((b, i) => b / seRobust[i]);
  const pRobust = tRobust.map(t => tTwoTailP(Math.abs(t), dfRes));
  const ciLowRobust = beta.map((b, i) => b - tcrit * seRobust[i]);
  const ciHighRobust = beta.map((b, i) => b + tcrit * seRobust[i]);

  // 信息准则
  const aic = n * Math.log(rss / n) + 2 * k;
  const bic = n * Math.log(rss / n) + k * Math.log(n);

  // 诊断
  const dw = durbinWatson(resid);
  const jb = jarqueBera(resid);
  const bp = breuschPagan(resid, hasIntercept ? Xd : Xd.map(row => [1, ...row]));
  const vif = computeVIF(Xd, hasIntercept);
  const reset = ramseyReset(y, Xd, yhat, rss, dfRes);
  const covNormal = XtXinv.map(row => row.map(v => v * sigma2));

  const names = hasIntercept ? ['常数项', ...varNames] : [...varNames];

  return {
    names, beta, se, t: tstat, p: pval,
    ciLow, ciHigh,
    seRobust, tRobust, pRobust, ciLowRobust, ciHighRobust,
    covNormal, covRobust: covariance,
    n, k, dfRes, dfModel,
    r2, adjR2, rss, tss, sigma: Math.sqrt(sigma2),
    fstat, fPval: fP, robustF, robustFP,
    aic, bic,
    dw, jb, bp, vif, reset,
    yhat, resid,
    XtXinv,     // 供预测使用
  };
}

// ============================================================
// Ramsey RESET 设定偏误检验（增广 ŷ² 与 ŷ³）
// ============================================================
function ramseyReset(y, Xd, yhat, rssBase, dfRes) {
  const n = y.length;
  if (!(rssBase > 0) || dfRes <= 3) return null;
  const meanY = yhat.reduce((a, b) => a + b, 0) / n;
  const scale = Math.sqrt(yhat.reduce((s, v) => s + (v - meanY) ** 2, 0) / n);
  if (!(scale > 1e-10)) return null;
  const z = yhat.map(v => (v - meanY) / scale);
  const Xaug = Xd.map((row, i) => row.concat([z[i] * z[i], z[i] * z[i] * z[i]]));
  try {
    const Xt = transpose(Xaug);
    const XtXinv = inv(matMul(Xt, Xaug));
    const betaAug = matMul(XtXinv, matMul(Xt, y.map(v => [v]))).map(r => r[0]);
    let rssAug = 0;
    for (let i = 0; i < n; i++) {
      const pred = Xaug[i].reduce((s, v, j) => s + v * betaAug[j], 0);
      rssAug += (y[i] - pred) ** 2;
    }
    const df1 = 2, df2 = dfRes - 2;
    if (!(rssAug > 0) || df2 <= 0) return null;
    const f = Math.max(0, (rssBase - rssAug) / df1) / (rssAug / df2);
    return { f, df1, df2, pval: fPval(f, df1, df2) };
  } catch (e) {
    return null;
  }
}

// ============================================================
// WLS 加权最小二乘估计（权重 w_i > 0）
// ============================================================
function wls(y, X, weights, varNames, hasIntercept) {
  const n = y.length;
  if (!Array.isArray(weights) || weights.length !== n) throw new Error('WLS 权重列长度不匹配');
  const sw = weights.map(w => {
    if (!Number.isFinite(w) || !(w > 0)) throw new Error('WLS 权重列的所有有效观测必须严格大于 0');
    return Math.sqrt(w);
  });
  let Xd = X.map((r, i) => (hasIntercept ? [1, ...r] : [...r]).map(v => v * sw[i]));
  const yw = y.map((v, i) => v * sw[i]);
  const k = Xd[0].length;
  if (n <= k) throw new Error(`样本量不足：N=${n}，需要 > ${k} 个观测`);

  const Xt = transpose(Xd);
  const XtXinv = inv(matMul(Xt, Xd));
  const beta = matMul(XtXinv, matMul(Xt, yw.map(v => [v]))).map(r => r[0]);

  const Xorig = X.map(r => (hasIntercept ? [1, ...r] : [...r]));
  const yhat = Xorig.map(row => row.reduce((s, v, j) => s + v * beta[j], 0));
  const resid = y.map((v, i) => v - yhat[i]);
  const wResid = resid.map((e, i) => e * sw[i]);
  const wSum = weights.reduce((a, b) => a + b, 0);
  const wMeanY = hasIntercept ? y.reduce((s, v, i) => s + weights[i] * v, 0) / wSum : 0;
  let rss = 0, tss = 0;
  for (let i = 0; i < n; i++) {
    rss += weights[i] * resid[i] * resid[i];
    tss += weights[i] * (y[i] - wMeanY) * (y[i] - wMeanY);
  }
  const dfRes = n - k;
  const sigma2 = rss / dfRes;
  const covNormal = XtXinv.map(row => row.map(v => v * sigma2));
  const se = covNormal.map((row, i) => Math.sqrt(Math.max(0, row[i])));
  const tstat = beta.map((b, i) => b / se[i]);
  const pval = tstat.map(t => tTwoTailP(Math.abs(t), dfRes));
  const r2 = tss > 0 ? 1 - rss / tss : 0;
  const interceptDf = hasIntercept ? 1 : 0;
  const adjR2 = 1 - (1 - r2) * (n - interceptDf) / dfRes;
  const dfModel = k - interceptDf;
  const fstat = dfModel > 0 ? ((tss - rss) / dfModel) / (rss / dfRes) : 0;
  const fP = dfModel > 0 ? fPval(fstat, dfModel, dfRes) : 1;
  const tcrit = tCrit(0.05, dfRes);

  const covRobust = robustCovariance(Xd, wResid, XtXinv, n, k);
  const seRobust = covRobust.map((row, i) => Math.sqrt(Math.max(0, row[i])));
  const tRobust = beta.map((b, i) => b / seRobust[i]);
  const pRobust = tRobust.map(t => tTwoTailP(Math.abs(t), dfRes));

  let robustF = NaN;
  try {
    const b = beta.slice(interceptDf), seSlope = seRobust.slice(interceptDf);
    if (dfModel && seSlope.every(v => Number.isFinite(v) && v > 0)) {
      const corr = covRobust.slice(interceptDf).map((row, i) => row.slice(interceptDf).map((v, j) => v / seSlope[i] / seSlope[j]));
      const z = b.map((v, i) => [v / seSlope[i]]);
      robustF = matMul(matMul(transpose(z), inv(corr)), z)[0][0] / dfModel;
    }
  } catch (ignore) {}

  return {
    weighted: true,
    names: hasIntercept ? ['常数项', ...varNames] : [...varNames],
    beta, se, t: tstat, p: pval,
    ciLow: beta.map((b, i) => b - tcrit * se[i]),
    ciHigh: beta.map((b, i) => b + tcrit * se[i]),
    seRobust, tRobust, pRobust,
    ciLowRobust: beta.map((b, i) => b - tcrit * seRobust[i]),
    ciHighRobust: beta.map((b, i) => b + tcrit * seRobust[i]),
    covNormal, covRobust,
    n, k, dfRes, dfModel, r2, adjR2, rss, tss, sigma: Math.sqrt(sigma2),
    fstat, fPval: fP, robustF, robustFP: Number.isFinite(robustF) && robustF >= 0 ? fPval(robustF, dfModel, dfRes) : NaN,
    aic: n * Math.log(rss / n) + 2 * k,
    bic: n * Math.log(rss / n) + k * Math.log(n),
    dw: durbinWatson(wResid),
    jb: jarqueBera(wResid),
    bp: breuschPagan(wResid, hasIntercept ? Xd : Xd.map(row => [1, ...row])),
    vif: computeVIF(Xorig, hasIntercept),
    reset: ramseyReset(yw, Xd, yhat.map((v, i) => v * sw[i]), rss, dfRes),
    yhat, resid, XtXinv,
  };
}

// ============================================================
// 线性约束 Wald 检验（H0: β_a - β_b = c / β_a + β_b = c / β_a = c）
// ============================================================
function waldLinearTest(res, idxA, idxB, mode = 'eq', rhs = 0, useRobust = false) {
  const k = res.beta.length;
  if (idxA < 0 || idxA >= k) throw new Error('请选择有效的第一个系数。');
  const r = new Array(k).fill(0);
  let label = '';
  if (mode === 'val') {
    r[idxA] = 1;
    label = `β(${res.names[idxA]}) = ${rhs}`;
  } else {
    if (idxB < 0 || idxB >= k || idxA === idxB) throw new Error('请选择两个不同的变量系数。');
    r[idxA] = 1;
    r[idxB] = mode === 'sum' ? 1 : -1;
    label = `β(${res.names[idxA]}) ${mode === 'sum' ? '+' : '−'} β(${res.names[idxB]}) = ${rhs}`;
  }
  const V = useRobust && res.covRobust ? res.covRobust : res.covNormal;
  if (!V) throw new Error('当前结果缺少协方差矩阵。');
  let est = 0, variance = 0;
  for (let i = 0; i < k; i++) {
    est += r[i] * res.beta[i];
    for (let j = 0; j < k; j++) variance += r[i] * V[i][j] * r[j];
  }
  if (!(variance > 0)) throw new Error('约束方差为零，无法计算 Wald 检验。');
  const diff = est - rhs;
  const se = Math.sqrt(variance);
  const t = diff / se;
  const f = t * t;
  const p = fPval(f, 1, res.dfRes);
  return {
    label, est, rhs, diff, se, t, f, df1: 1, df2: res.dfRes, p,
    rejected: p < 0.05,
    verdict: p < 0.05
      ? `F(1, ${res.dfRes}) = ${f.toFixed(3)}（p = ${p < 0.0001 ? '<0.0001' : p.toFixed(4)}），在 5% 水平上拒绝原假设「${label}」。`
      : `F(1, ${res.dfRes}) = ${f.toFixed(3)}（p = ${p.toFixed(4)}），未能在 5% 水平上拒绝原假设「${label}」。`,
  };
}

module.exports = { ols, wls, waldLinearTest };
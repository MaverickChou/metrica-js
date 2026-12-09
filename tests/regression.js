const assert = require('node:assert/strict')
const { ols } = require('../src/ols')
const { fitIV } = require('../src/iv')
const { chi2Pval } = require('../src/dist')

function close(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-9, actual + ' differs from ' + expected)
}

// Centered regressor, sum(x^2) = 10, RSS = 14, sum(x^2 e^2) = 16.
const x = [-2, -1, 0, 1, 2]
const e = [1, -2, 2, -2, 1]
const y = x.map((v, i) => 1 + 3 * v + e[i])
const fit = ols(y, x.map(v => [v]), ['x'], true)
close(fit.beta[0], 1)
close(fit.beta[1], 3)
close(fit.se[1], Math.sqrt(14 / 30))
close(fit.seRobust[1], Math.sqrt((5 / 3) * 16 / 100))
assert.equal(fit.dfRes, 3)

// In the IV example x = z + e, so sum(z*x) = 10 and sum(z*y) = 30.
const rows = x.map((z, i) => {
  const endogenous = z + e[i]
  return [1 + 3 * endogenous + e[i], endogenous, z]
})
const iv = fitIV(rows, ['y', 'x', 'z'], [1, 2, 4])
close(iv.coefficients[0].value, 1)
close(iv.coefficients[1].value, 3)
close(iv.coefficients[1].se, Math.sqrt(14 / 30))
close(chi2Pval(2, 2), Math.exp(-1))
console.log('OLS, HC1, 2SLS and chi-square reference checks passed.')

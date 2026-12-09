const { ols } = require('../src/ols')
const { fitIV } = require('../src/iv')

// A synthetic instrument z and a disturbance u with zero sample covariance.
const z = [-2, -1, 0, 1, 2]
const u = [1, -2, 2, -2, 1]
const rows = z.map((instrument, i) => {
  const x = instrument + u[i]
  return [1 + 3 * x + u[i], x, instrument]
})
const ordinary = ols(rows.map(row => row[0]), rows.map(row => [row[1]]), ['x'], true)
const iv = fitIV(rows, ['y', 'x', 'z'], [1, 2, 4])
console.table([
  { method: 'OLS', slope: ordinary.beta[1], se: ordinary.se[1] },
  { method: 'OLS (HC1)', slope: ordinary.beta[1], se: ordinary.seRobust[1] },
  { method: '2SLS', slope: iv.coefficients[1].value, se: iv.coefficients[1].se }
])

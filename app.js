'use strict'
const el = id => document.getElementById(id)
let dataset
const sample = 'y,x,z\n-1,-1,-2\n-10,-3,-1\n9,2,0\n-4,-1,1\n11,3,2'
function invalidate() {
  el('result').hidden = true
  el('status').textContent = ''
}
function chooseRoles() {
  invalidate()
  const iv = el('method').value === 'iv'
  const choices = iv ? ['忽略', '因变量 Y', '内生变量', '控制变量', '排除工具变量'] : ['忽略', '因变量 Y', '解释变量 X']
  el('roles').replaceChildren()
  dataset.header.forEach((name, i) => {
    const label = document.createElement('label')
    label.textContent = name
    const select = document.createElement('select')
    choices.forEach((choice, n) => select.add(new Option(choice, n)))
    select.value = i === 0 ? 1 : i === 1 ? 2 : iv && i === 2 ? 4 : 0
    label.append(select)
    el('roles').append(label)
  })
}
function read() {
  invalidate()
  el('model').hidden = true
  dataset = Metrica.table.parseTable(el('data').value.trim(), true)
  if (!dataset || dataset.trimmed || dataset.header.length < 2 || !dataset.rows.length) {
    el('status').textContent = '请粘贴至少两列，含表头和观测值。上限为 60 列、5000 行和 30000 个数据单元格。'
    return
  }
  chooseRoles()
  el('model').hidden = false
  el('status').textContent = '已读取 ' + dataset.rows.length + ' 行数据，请确认变量角色。'
}
function render(values) {
  el('rows').replaceChildren()
  for (const [name, ...numbers] of values) {
    const row = el('rows').insertRow()
    row.insertCell().textContent = name
    numbers.forEach(v => { row.insertCell().textContent = Number.isFinite(v) ? v.toFixed(4) : '—' })
  }
}
function run() {
  invalidate()
  try {
    const roles = Array.from(el('roles').querySelectorAll('select'), s => Number(s.value))
    const cols = roles.map((role, i) => role ? i : -1).filter(i => i >= 0)
    const selected = cols.map(i => roles[i])
    if (selected.filter(v => v === 1).length !== 1 || !selected.includes(2)) throw Error('请选择一个因变量和至少一个解释变量或内生变量。')
    const data = Metrica.table.selectSample(dataset.header, dataset.rows, cols)
    if (data.n < 2) throw Error('所选变量需要至少两行完整数值。')
    const robust = el('se').value === 'robust'
    let detail = ''
    if (el('method').value === 'iv') {
      const fit = Metrica.iv.fitIV(data.rows, data.header, selected, { seType: el('se').value })
      render(fit.coefficients.map(c => [c.name, c.value, c.se, c.p]))
      detail = '2SLS'
    } else {
      const y = selected.indexOf(1)
      const predictors = selected.map((r, i) => r === 2 ? i : -1).filter(i => i >= 0)
      const fit = Metrica.ols.ols(data.rows.map(r => r[y]), data.rows.map(r => predictors.map(i => r[i])), predictors.map(i => data.header[i]), true)
      render(fit.names.map((name, i) => [name, fit.beta[i], (robust ? fit.seRobust : fit.se)[i], (robust ? fit.pRobust : fit.p)[i]]))
      detail = 'OLS · R² ' + fit.r2.toFixed(4)
    }
    el('summary').textContent = detail + ' · 含截距 · ' + (robust ? '稳健标准误' : '常规标准误') + ' · N = ' + data.n + ' · 排除缺失或非数值行 ' + data.excluded.length
    el('result').hidden = false
  } catch (err) {
    el('status').textContent = err.message
  }
}
el('example').onclick = () => { el('data').value = sample; read() }
el('read').onclick = read
el('data').oninput = () => { invalidate(); el('model').hidden = true }
el('method').onchange = chooseRoles
el('roles').onchange = invalidate
el('se').onchange = invalidate
el('run').onclick = run

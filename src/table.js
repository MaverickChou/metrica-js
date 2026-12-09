function columnName(value, index) {
  return String(value == null ? '' : value).trim() || `第 ${index + 1} 列`;
}

function numericValue(value) {
  const text = String(value == null ? '' : value).trim();
  return text === '' ? NaN : Number(text);
}

function selectSample(headers, rows, columns) {
  const header = columns.map(i => columnName(headers[i], i));
  const sample = [];
  const excluded = [];
  rows.forEach((row, rowIndex) => {
    const invalid = [];
    const values = columns.map((col, i) => {
      const value = numericValue(row[col]);
      if (!Number.isFinite(value)) {
        const reason = String(row[col] == null ? '' : row[col]).trim() ? '非数值' : '缺失';
        invalid.push(header[i] + '（' + reason + '）');
      }
      return value;
    });
    if (invalid.length) excluded.push('第 ' + (rowIndex + 1) + ' 行：' + invalid.join('、'));
    else sample.push(values);
  });
  return { header, rows: sample, n: sample.length, k: columns.length, excluded };
}

function fromGrid(grid, firstRowIsHeader = false) {
  if (!grid.length) return null;
  const hasHeader = firstRowIsHeader || grid[0].some(v => String(v == null ? '' : v).trim() && !Number.isFinite(numericValue(v)));
  const fullWidth = grid.reduce((max, row) => Math.max(max, row.length), 0);
  const width=Math.min(fullWidth,60);
  const limit=Math.min(5000,Math.floor(30000/Math.max(1,width)));
  const header = Array.from({ length: width }, (_, i) =>
    hasHeader ? columnName(grid[0][i], i) : (i === 0 ? 'y' : 'x' + i));
  const rows = grid.slice(hasHeader ? 1 : 0,limit+(hasHeader?1:0)).map(row =>
    header.map((_, i) => String(row[i] == null ? '' : row[i])));
  return fullWidth>width || grid.length-(hasHeader?1:0)>limit ? {header,rows,trimmed:true} : {header,rows};
}

function parseTable(text, firstRowIsHeader = false) {
  const input = text.replace(/^\uFEFF/, '').replace(/\r\n?/g, '\n').replace(/\n+$/, '');
  // 只检查第一条完整记录中未加引号的分隔符，包括跨行表头。
  let quotedHeader = false;
  const outside = new Set();
  for (let i = 0; i < input.length; i++) {
    const ch = input[i];
    if (ch === '"') {
      if (quotedHeader && input[i + 1] === '"') i++;
      else quotedHeader = !quotedHeader;
    } else if (!quotedHeader) {
      if (ch === '\n') break;
      outside.add(ch);
    }
  }
  let delimiter = ['\t', ',', ';', '，', '、'].find(d => outside.has(d));
  if (!delimiter && input.startsWith('"')) delimiter = ',';
  if (!delimiter && firstRowIsHeader) delimiter = ',';
  if (!delimiter) return fromGrid(input.split('\n').map(line => line.trim().split(/\s+/)));
  const grid = [];
  let row = [], field = '', quoted = false;
  for (let i = 0; i < input.length; i++) {
    const ch = input[i];
    if (ch === '"') {
      if (quoted && input[i + 1] === '"') {
        field += '"';
        i++;
      } else quoted = !quoted;
    } else if (!quoted && (ch === delimiter || ch === '\n')) {
      row.push(field);
      field = '';
      if (ch === '\n') {
        grid.push(row);
        row = [];
      }
    } else field += ch;
  }
  row.push(field);
  grid.push(row);
  return fromGrid(grid, firstRowIsHeader);
}

module.exports = { columnName, numericValue, selectSample, fromGrid, parseTable };

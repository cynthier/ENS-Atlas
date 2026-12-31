const colors = [
  '#da5272', '#3089ce', '#3a9b43', '#d76136', '#7866d3', '#00a977',
  '#ad7521', '#bd52b3', '#008b95', '#789500', '#41689c', '#ea9164',
  '#684790', '#467661', '#bf819d', '#948134', '#3885aa', '#9f6043',
  '#503785', '#5d9394', '#c93c53', '#2791b8', '#6da832', '#e08b19',
  '#8c5bb8', '#149e8a', '#b35c88', '#526b8c'
]
const color = (field, k) => colors[Math.max(0, field.labels.indexOf(k)) % colors.length]
const median = values => quantile(values.sort((a, b) => a - b), .5)

function quantile(a, q) {
  const i = q * (a.length - 1), j = Math.floor(i)
  return a[j] + (i - j) * (a[Math.ceil(i)] - a[j])
}

function getCoords(xy, i) {
  return Array.isArray(xy[0]) ? xy[i] : [xy[2 * i], xy[2 * i + 1]]
}

function bounds(genes, ids) {
  const valid = genes.filter(g => g && !g.missing)
  const a = valid.flatMap(g => ids.map(i => g.values[i]).filter(Number.isFinite)).sort((a, b) => a - b)
  if (!a.length) return [0, 1]
  const min = val('min') === '' ? quantile(a, num('low') / 100) : num('min')
  const max = val('max') === '' ? quantile(a, num('high') / 100) : num('max')
  if (!Number.isFinite(min + max) || min > max) throw Error('Check cutoff and percentile limits.')
  return [min, max === min ? min + 1 : max]
}

function unavailablePlot(title, message) {
  return {
    title,
    isScatter: false,
    traces: [],
    layout: {
      xaxis: { visible: false },
      yaxis: { visible: false },
      annotations: [{ text: message, x: 0.5, y: 0.5, xref: 'paper', yref: 'paper', showarrow: false, font: { size: 14, color: '#6b7e80' } }],
    },
  }
}

function mapPlot(d, ids, field, red, g, limits, title) {
  if (g && g.missing) return unavailablePlot(title, `${g.query} not detected in ${d.name}`)
  const xy = d.embeddings[red]
  const flat = !Array.isArray(xy[0])
  const axisLabel = (d.embedding_labels && d.embedding_labels[red]) || red
  const groups = g
    ? new Map([['Measured', ids.filter(i => Number.isFinite(g.values[i]))], ['Unmeasured', ids.filter(i => !Number.isFinite(g.values[i]))]])
    : splitCells(ids, field)
  const traces = [], annotations = []
  for (const [k, cells] of groups) {
    if (!cells.length) continue
    const measured = g && k === 'Measured'
    if (measured && on('order')) cells.sort((i, j) => g.values[i] - g.values[j])
    const x = new Float32Array(cells.length)
    const y = new Float32Array(cells.length)
    for (let m = 0; m < cells.length; m++) {
      const idx = cells[m]
      if (flat) {
        x[m] = xy[2 * idx]
        y[m] = xy[2 * idx + 1]
      } else {
        x[m] = xy[idx][0]
        y[m] = xy[idx][1]
      }
    }
    const marker = { size: num('size'), opacity: num('opacity'), color: g ? '#ccd1d4' : color(field, k) }
    if (measured) {
      const c = new Float32Array(cells.length)
      for (let m = 0; m < cells.length; m++) c[m] = g.values[cells[m]]
      Object.assign(marker, {
        color: c,
        colorscale: val('palette'),
        cmin: limits[0],
        cmax: limits[1],
        showscale: on('legend'),
        colorbar: { title: 'log1p(CP10K)', thickness: 14 },
      })
    }
    traces.push({
      type: 'scattergl',
      mode: 'markers',
      name: k,
      x,
      y,
      marker,
      showlegend: !g || !measured,
      text: cells.map(i => cellName(d, i) + '<br>' + field.values[i] + (g ? '<br>' + g.name + ' · ' + (measured ? g.values[i].toPrecision(4) : 'Unmeasured') : '')),
      hoverinfo: 'text',
    })
    if (!g && on('labels')) {
      annotations.push({ x: median(Array.from(x)), y: median(Array.from(y)), text: k, showarrow: false, bgcolor: 'rgba(255,255,255,.78)', font: { size: 11 } })
    }
  }
  return {
    title,
    isScatter: true,
    traces,
    layout: {
      annotations,
      xaxis: { title: axisLabel + ' 1', zeroline: false, constrain: 'domain' },
      yaxis: { title: axisLabel + ' 2', scaleanchor: 'x', scaleratio: 1, constrain: 'domain', zeroline: false },
    },
  }
}

const piePalettes = {
  maintype: ['#15616d', '#2a9d8f', '#e76f51', '#e9c46a', '#457b9d', '#7c63a6', '#8ab17d', '#c85a72'],
  age: ['#d96b52', '#e89d58', '#68a691', '#287271', '#264653', '#5c6b82', '#94a7b5', '#b8869b'],
  dataset: ['#1b6b72', '#3399ad', '#48a97c', '#e6a145', '#d9664a', '#8367b5', '#4b7ea6', '#c45b78', '#6e9a7d', '#b57f52', '#5f87a8', '#9e7297', '#4e9694', '#cf9c69', '#8391a6'],
  organ: ['#18756a', '#3589b0', '#d67452', '#c89f2b', '#7663a3', '#58a382', '#b55875', '#677a91'],
}

function donutPlot(d, colName, title, paletteKey) {
  const field = d.columns[colName]
  const counts = [...splitCells(d.indices, field)]
    .map(([label, cells]) => ({ label, count: cells.length }))
    .sort((a, b) => b.count - a.count)
  const total = d.n_cells
  const pal = piePalettes[paletteKey] || colors
  const sliceColors = counts.map((_, i) => pal[i % pal.length])
  const pctTexts = counts.map(c => {
    const pct = 100 * c.count / total
    return pct >= 5.5 ? pct.toFixed(1) + '%' : ''
  })
  return {
    title,
    colName,
    counts,
    total,
    sliceColors,
    traces: [{
      type: 'pie',
      labels: counts.map(c => c.label),
      values: counts.map(c => c.count),
      hole: 0.58,
      sort: false,
      direction: 'clockwise',
      rotation: 0,
      text: pctTexts,
      textinfo: 'text',
      textposition: 'inside',
      insidetextorientation: 'horizontal',
      textfont: { family: 'Arial', size: 11.5, color: '#ffffff' },
      marker: { colors: sliceColors, line: { color: '#ffffff', width: 2.2 } },
      hovertemplate: '<b>%{label}</b><br>%{value:,} cells (%{percent})<extra></extra>',
      hoverlabel: { bgcolor: '#123d42', bordercolor: '#123d42', font: { color: '#ffffff', size: 12.5 } },
      pull: counts.map((_, i) => i === 0 ? 0.015 : 0),
    }],
    layout: {
      margin: { l: 8, r: 8, t: 8, b: 8 },
      showlegend: false,
      paper_bgcolor: 'rgba(0,0,0,0)',
      plot_bgcolor: 'rgba(0,0,0,0)',
      annotations: [{
        text: `<b>${format(total)}</b><br><span style="font-size:11px;color:#5d787a">cells</span>`,
        x: 0.5,
        y: 0.5,
        showarrow: false,
        font: { family: 'Arial', size: 17, color: '#123d42' },
      }],
    },
  }
}

function dotPlot(rows, panel, title, groupOrder = null) {
  const data = rows.filter(r => r.panel === panel)
  if (!data.length) return unavailablePlot(title, 'No matching genes detected for DotPlot')
  const present = unique(data.map(r => r.group))
  const defaultOrder = groupOrder ? groupOrder.filter(g => present.includes(g)).concat(present.filter(g => !groupOrder.includes(g))) : present.sort()
  const order = unique([...val('first').split(',').map(s => s.trim()).filter(s => present.includes(s)), ...defaultOrder])
  const metric = on('scaled') ? 'scaled' : 'average'
  const values = rows.map(r => r[metric]).filter(Number.isFinite)
  const lo = values.length ? Math.min(...values) : 0, hi = values.length ? Math.max(...values) : 1
  const horizontal = on('flip') ? 'group' : 'gene', vertical = on('flip') ? 'gene' : 'group'
  const axis = k => ({
    type: 'category',
    categoryorder: 'array',
    categoryarray: k === 'group' ? order : unique(data.map(r => r.gene)),
    automargin: true,
  })
  const traces = []
  for (const valid of [true, false]) {
    const part = data.filter(r => Number.isFinite(r[metric]) === valid && r.cells)
    if (!part.length) continue
    traces.push({
      type: 'scatter',
      mode: 'markers',
      showlegend: false,
      x: part.map(r => r[horizontal]),
      y: part.map(r => r[vertical]),
      marker: {
        size: part.map(r => num('dots') * Math.sqrt(r.percent / 100)),
        symbol: val('shape'),
        color: valid ? part.map(r => r[metric]) : '#bbb',
        cmin: lo,
        cmax: hi === lo ? lo + 1 : hi,
        colorscale: val('palette'),
        showscale: valid && on('legend'),
        colorbar: { title: on('scaled') ? 'Scaled mean' : 'Mean CP10K', thickness: 13 },
      },
      text: part.map(r => `${r.gene} · ${r.group}<br>n = ${format(r.cells)}<br>${r.percent.toFixed(2)}% expressing<br>${metric} = ${Number.isFinite(r[metric]) ? r[metric].toPrecision(4) : 'NA'}`),
      hoverinfo: 'text',
    })
  }
  return { title, isScatter: false, traces, layout: { xaxis: { ...axis(horizontal), tickangle: -num('angle') }, yaxis: axis(vertical) } }
}

function violinPlot(ids, field, g, title, range) {
  if (g.missing) return unavailablePlot(title, `${g.query} not detected`)
  const traces = []
  const byGroup = splitCells(ids, field)
  const orderedKeys = field.labels.filter(k => byGroup.has(k))
  for (const k of orderedKeys) {
    const cells = byGroup.get(k)
    const y = cells.map(i => g.values[i]).filter(Number.isFinite)
    if (!y.length) continue
    const name = `${k} (${format(y.length)})`
    traces.push({
      type: 'violin',
      x: y.map(() => name),
      y,
      name,
      width: num('vwidth'),
      line: { color: color(field, k) },
      points: on('points') ? 'all' : false,
      marker: { size: 2 },
      box: { visible: on('box') },
      spanmode: 'hard',
    })
    if (on('median')) {
      traces.push({ type: 'scatter', mode: 'markers', x: [name], y: [median([...y])], marker: { color: '#222', size: 6 }, showlegend: false })
    }
  }
  return { title, isScatter: false, traces, layout: { xaxis: { type: 'category', tickangle: -45, automargin: true }, yaxis: { title: 'log1p(CP10K)', range } } }
}

function composition(d, panels, field, rows) {
  const present = unique([...panels.values()].flatMap(ids => ids.map(i => field.values[i])))
  const groups = field.labels.filter(g => present.includes(g))
  const pct = val('chart') === 'Percentage stacked bar' || val('metric') === 'Cell percentage'
  const x = [...panels.keys()]
  const counts = [...panels.values()].map(ids => splitCells(ids, field))
  const z = groups.map(group => x.map((panel, j) => {
    const cells = counts[j].get(group)?.length || 0
    const denominator = panels.get(panel).length
    const percent = 100 * cells / denominator
    rows.push({ dataset: d.name, panel, group, cells, denominator, percent })
    return pct ? percent : cells
  }))
  const heat = val('chart') === 'Heatmap'
  const traces = heat
    ? [{ type: 'heatmap', x, y: groups, z, colorscale: 'Viridis', showscale: on('legend') }]
    : groups.map((name, j) => ({ type: 'bar', name, x, y: z[j], marker: { color: color(field, name) } }))
  return {
    title: pct ? 'Cell percentage within each stratum' : 'Cell counts',
    isScatter: false,
    traces,
    layout: { barmode: val('chart') === 'Bar' ? 'group' : 'stack', xaxis: { type: 'category', automargin: true }, yaxis: { automargin: true } },
  }
}

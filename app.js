let manifest, orthos, current, revision = 0, rows = [], tablePage = 0, renderedCharts = []
const MAX_LIVE_WEBGL = 8

function options(id, items, choice, labelMap = null) {
  $(id).replaceChildren(...items.map(x => new Option(x ? (labelMap?.[x] || x) : 'None', x)))
  if (choice !== undefined) $(id).value = choice
}

function multi(parent, id, label, items) {
  const node = document.createElement('label')
  node.textContent = label
  const select = document.createElement('select')
  select.multiple = true
  select.id = id
  node.append(select)
  $(parent).append(node)
  options(id, items)
}

function configure(d) {
  current = d
  const fields = Object.keys(d.columns)
  options('group', fields, d.celltype)
  options('split', ['', ...fields], '')
  options('embedding', Object.keys(d.embeddings), d.reduction, d.embedding_labels)
  $('filters').innerHTML = '<small>Ctrl / Cmd-click to toggle. Empty includes all.</small>'
  for (const n of unique([d.celltype, d.columns.new_lineage ? 'new_lineage' : null, d.columns.neuron_subtype ? 'neuron_subtype' : null, d.sample, d.time, d.group].filter(Boolean))) {
    multi('filters', 'filter-' + n, n, d.columns[n].labels)
  }
  const embNames = Object.keys(d.embeddings).map(k => d.embedding_labels?.[k] || k).join(', ')
  $('facts').querySelector('p').textContent =
    `${d.description} Normalization: ${d.normalization}. Embeddings: ${embNames}. ` +
    `${d.time}: ${d.columns[d.time].labels.join(', ')}` +
    (d.group ? ` · ${d.group}: ${d.columns[d.group].labels.join(', ')}` : '')
}

function buildCompareControls(allDatasets) {
  const host = $('compare')
  if (host.children.length) return
  host.innerHTML = '<small>Select 2 or 3 datasets to compare side by side. Choose a grouping column (e.g. neuron_subtype vs anno) and optional cell-type filter per dataset.</small>'
  for (const d of allDatasets) {
    const card = document.createElement('div')
    card.className = 'compare-card'

    const checkLabel = document.createElement('label')
    const cb = document.createElement('input')
    cb.type = 'checkbox'
    cb.id = 'cmp-use-' + d.id
    cb.checked = true
    checkLabel.append(cb, document.createTextNode(d.name))
    card.append(checkLabel)

    const grpLabel = document.createElement('label')
    grpLabel.textContent = 'Group by'
    const grpSel = document.createElement('select')
    grpSel.id = 'cmp-group-' + d.id
    for (const f of Object.keys(d.columns)) grpSel.append(new Option(f, f))
    grpSel.value = d.celltype
    grpLabel.append(grpSel)
    card.append(grpLabel)

    const filterLabel = document.createElement('label')
    filterLabel.textContent = 'Filter groups'
    const filterSel = document.createElement('select')
    filterSel.multiple = true
    filterSel.id = 'types-' + d.id
    filterLabel.append(filterSel)
    card.append(filterLabel)

    host.append(card)
    const refreshFilter = () => options('types-' + d.id, d.columns[grpSel.value].labels)
    refreshFilter()
    grpSel.onchange = refreshFilter
  }
}

function renderAtlasCards(activeId) {
  $('atlas-cards').innerHTML = manifest.datasets.map(ds =>
    `<div class="atlas-card ${ds.id === activeId ? 'active' : ''}" data-ds="${ds.id}">` +
    `<h3>${escapeHTML(ds.name)}</h3>` +
    `<div class="meta">${format(ds.n_cells)} cells · ${format(ds.n_genes)} genes · ${ds.studies} studies</div>` +
    `<p>${escapeHTML(ds.summary)}</p></div>`
  ).join('')
  $('atlas-cards').querySelectorAll('.atlas-card').forEach(card => {
    card.onclick = () => {
      $('dataset').value = card.dataset.ds
      render()
    }
  })
}

function overviewPieSpecs(d) {
  const maintypeCol = d.columns.final_maintype ? 'final_maintype' : (d.columns.new_lineage ? 'new_lineage' : (d.columns.maintype ? 'maintype' : d.celltype))
  const organCol = d.columns.organ ? 'organ' : (d.columns.tissue ? 'tissue' : d.group)
  const organTitle = d.columns.organ ? 'Organ' : 'Culture Source'
  return [
    { col: d.sample, title: 'Dataset / Study', palette: 'dataset' },
    { col: d.time, title: 'Age / Stage', palette: 'age' },
    { col: organCol, title: organTitle, palette: 'organ' },
    { col: maintypeCol, title: 'Cell Type (Main Type)', palette: 'maintype' },
  ].filter(spec => spec.col && d.columns[spec.col])
}

async function renderOverviewPies(d, ticket) {
  const host = $('overview-pies')
  host.replaceChildren()
  const specs = overviewPieSpecs(d)
  for (const spec of specs) {
    if (ticket !== revision) return
    const chart = donutPlot(d, spec.col, spec.title, spec.palette)
    const card = document.createElement('div')
    card.className = 'pie-card'
    card.innerHTML =
      `<div class="pie-head"><span class="pie-title">${escapeHTML(spec.title)}</span>` +
      `<span class="pie-sub">${chart.counts.length} groups · ${escapeHTML(spec.col)}</span></div>`
    const body = document.createElement('div')
    body.className = 'pie-body'
    const plotDiv = document.createElement('div')
    plotDiv.className = 'pie-plot'
    const legend = document.createElement('ul')
    legend.className = 'pie-legend'
    legend.innerHTML = chart.counts.map((item, i) => {
      const pct = (100 * item.count / chart.total).toFixed(1)
      return `<li title="${escapeHTML(item.label)}: ${format(item.count)} cells (${pct}%)">` +
        `<span class="pie-dot" style="background:${chart.sliceColors[i]}"></span>` +
        `<span class="pie-name">${escapeHTML(item.label)}</span>` +
        `<span class="pie-val"><strong>${pct}%</strong>(${format(item.count)})</span></li>`
    }).join('')
    body.append(plotDiv, legend)
    card.append(body)
    host.append(card)
    await Plotly.newPlot(plotDiv, chart.traces, chart.layout, {
      responsive: true,
      displayModeBar: false,
      displaylogo: false,
    })
  }
}

function overview(d) {
  renderAtlasCards(d.id)
  const stats = {
    Cells: d.n_cells,
    Genes: d.genes.length,
    'Cell types': d.columns[d.celltype].labels.length,
    Studies: d.columns[d.sample].labels.length,
  }
  $('stats').innerHTML = Object.entries(stats).map(([k, v]) => `<div>${k}<strong>${format(v)}</strong></div>`).join('')
  const distCols = unique([d.celltype, d.columns.final_maintype ? 'final_maintype' : null, d.columns.new_lineage ? 'new_lineage' : null, d.columns.neuron_subtype ? 'neuron_subtype' : null, d.time, d.sample, d.columns.organ ? 'organ' : (d.columns.tissue ? 'tissue' : null), d.group].filter(Boolean))
  $('distributions').innerHTML = distCols.map(n => {
    const counts = [...splitCells(d.indices, d.columns[n])].sort((a, b) => b[1].length - a[1].length)
    return `<div><strong>${escapeHTML(n)} distribution</strong><table>` +
      counts.map(([k, v]) => `<tr><td>${escapeHTML(k)}</td><td>${format(v.length)}</td></tr>`).join('') +
      '</table></div>'
  }).join('')
}

function analyze(d, p, genes, groupCol = null) {
  const colName = p === 0 ? d.celltype : (p === 6 ? (groupCol || d.celltype) : val('group'))
  const field = d.columns[colName]
  const red = p === 0 || p === 6 ? d.reduction : val('embedding')
  let ids = d.indices
  const filters = p === 6 ? [$('types-' + d.id)] : p === 0 ? [] : document.querySelectorAll('#filters select')
  for (const element of filters) {
    const values = selected(element.id)
    const f = d.columns[p === 6 ? colName : element.id.slice(7)]
    if (values.length) ids = ids.filter(i => values.includes(f.values[i]))
  }
  if (!ids.length) throw Error('No cells match these filters in ' + d.name + '.')
  const panels = splitCells(ids, p === 0 || p === 6 ? null : d.columns[val('split')])
  const plots = [], results = [], notes = [`${d.name} · ${format(ids.length)} cells`]
  if (p === 0) overview(d)
  if (p === 5) return { plots: [composition(d, panels, field, results)], results, notes: [...notes, 'Percent denominator: all selected cells in each stratum.'] }

  if (p === 3 || p === 6) {
    const summary = summarize(d, panels, field, genes)
    results.push(...summary)
    for (const key of panels.keys()) plots.push(dotPlot(summary, key, `${d.name} · ${colName}${key === 'All cells' ? '' : ' · ' + key}`, field.labels))
    notes.push('Dot area = % expressing. Color = ' + (on('scaled') ? 'scaled average.' : 'mean CP10K (expm1).'))
  }
  if (p === 2 || p === 6) notes.push(on('shared') ? 'Shared gene scale.' : 'Separate gene scales, shared across splits.')

  if (p !== 3) {
    const shared = genes.length && on('shared') ? bounds(genes, ids) : null
    const maps = []
    for (const g of genes.length ? genes : [null]) {
      const validGene = g && !g.missing
      const limits = validGene && (shared || bounds([g], ids))
      const measured = validGene ? ids.map(i => g.values[i]).filter(Number.isFinite) : []
      const range = [0, Math.max(1, ...measured) * 1.05]
      if (validGene && measured.length < ids.length) notes.push(`${g.name} · ${format(ids.length - measured.length)} unmeasured`)
      for (const [key, cells] of panels) {
        const gLabel = g ? (g.query && g.query.toUpperCase() !== g.name.toUpperCase() ? `${g.name} (ortholog of ${g.query})` : g.name) : null
        const title = [d.name, gLabel, key === 'All cells' ? null : key].filter(Boolean).join(' · ')
        if (p === 4) {
          if (validGene) {
            const sizes = [...splitCells(cells, field).values()].map(v => v.filter(i => Number.isFinite(g.values[i])).length)
            if (Math.min(...sizes) < 5) notes.push(`${g.name} · ${key} has groups with fewer than five measured cells.`)
          }
          maps.push(violinPlot(cells, field, g, title, range))
        } else {
          maps.push(mapPlot(d, cells, field, red, g, limits, title))
        }
        if (p !== 6 && (!g || validGene)) {
          const xy = d.embeddings[red]
          const flat = !Array.isArray(xy[0])
          for (const i of cells) {
            const row = { cell: cellName(d, i), group: field.values[i], panel: key }
            if (p !== 4) {
              row.x = flat ? xy[2 * i] : xy[i][0]
              row.y = flat ? xy[2 * i + 1] : xy[i][1]
            }
            if (g) Object.assign(row, { gene: g.name, expression: g.values[i] })
            results.push(row)
          }
        }
      }
    }
    plots.unshift(...maps)
  }
  return { plots, results, notes }
}

function makeLayout(chart, isOverview = false) {
  if (isOverview) {
    return {
      title: { text: chart.title, font: { size: 16, color: '#123d42' } },
      font: { family: 'Arial', color: '#183b41' },
      margin: { l: 52, r: 16, t: 44, b: 105 },
      height: 640,
      showlegend: on('legend'),
      legend: { orientation: 'h', y: -0.15, x: 0.5, xanchor: 'center', font: { size: 11.5 } },
      ...chart.layout,
    }
  }
  return {
    title: { text: chart.title, font: { size: 15 } },
    font: { family: 'Arial', color: '#183b41' },
    margin: { l: 64, r: 28, t: 50, b: 58 },
    height: Math.max(340, num('height') * 82),
    showlegend: on('legend'),
    ...chart.layout,
  }
}

async function renderStaticSnapshot(article, chart, layout) {
  // Reuse a single temporary offscreen div so WebGL context count never exceeds browser limits
  let stage = $('webgl-stage')
  if (!stage) {
    stage = document.createElement('div')
    stage.id = 'webgl-stage'
    stage.style.cssText = 'position:fixed;left:0;top:0;opacity:0;z-index:-1;width:960px;height:600px;pointer-events:none'
    document.body.append(stage)
  }
  const w = Math.max(640, Math.round(article.clientWidth || 720))
  const h = layout.height
  stage.style.width = w + 'px'
  stage.style.height = h + 'px'
  await Plotly.newPlot(stage, chart.traces, { ...layout, width: w, height: h }, { displaylogo: false, staticPlot: true })
  const url = await Plotly.toImage(stage, { format: 'png', width: w, height: h, scale: 2 })
  Plotly.purge(stage)
  const img = document.createElement('img')
  img.className = 'plot-img'
  img.src = url
  img.alt = chart.title
  article.append(img)
}

async function render() {
  const ticket = ++revision
  const p = Math.max(0, pages.indexOf(decodeURIComponent(location.hash.slice(1))))
  document.querySelector('h1').textContent = pages[p]
  document.querySelector('nav').innerHTML = pages.map((name, i) => `<a class="${p === i ? 'active' : ''}" href="#${encodeURIComponent(name)}">${name}</a>`).join('')
  document.querySelectorAll('[data-pages]').forEach(el => el.hidden = !el.dataset.pages.includes(String(p)))
  $('dataset-wrap').hidden = p === 6
  $('facts').hidden = p !== 0
  $('dist-details').hidden = p !== 0
  $('visual-stage').classList.toggle('overview-layout', p === 0)
  $('downloads').hidden = $('table').hidden = true
  $('status').textContent = 'Loading cells…'
  for (const el of document.querySelectorAll('article > .plot, .pie-plot')) Plotly.purge(el)
  for (const id of ['charts', 'overview-pies', 'stats', 'distributions', 'rows', 'subtitle', 'atlas-cards']) $(id).replaceChildren()
  renderedCharts = []

  try {
    const d = await dataset(val('dataset'))
    if (ticket !== revision) return
    if (current !== d) configure(d)

    let list = [d]
    if (p === 6) {
      const all = await Promise.all(manifest.datasets.map(ds => dataset(ds.id)))
      if (ticket !== revision) return
      buildCompareControls(all)
      list = all.filter(item => on('cmp-use-' + item.id))
      if (!list.length) throw Error('Select at least one dataset to compare.')
    }

    const terms = [2, 3, 4, 6].includes(p) ? unique(val('genes').split(/[\s,;]+/).filter(Boolean)) : []
    if ([2, 3, 4, 6].includes(p) && (!terms.length || terms.length > 12)) throw Error('Enter one to twelve gene symbols.')

    $('subtitle').textContent = list.map(x => x.name).join('  /  ') + (terms.length ? ' · Unified CP10K + log1p' : '')

    const resolveNotes = []
    const analysis = await Promise.all(list.map(async item => {
      const resolved = terms.map(t => resolveGene(item, t, orthos, p === 6))
      for (const r of resolved) if (r.note) resolveNotes.push(r.note)
      // Deduplicate resolved indices while preserving order
      const seen = new Set()
      const uniqueResolved = []
      for (const r of resolved) {
        const key = r.index >= 0 ? 'idx:' + r.index : 'miss:' + r.query
        if (!seen.has(key)) {
          seen.add(key)
          uniqueResolved.push(r)
        }
      }
      const genes = await Promise.all(uniqueResolved.map(r => expression(item, r)))
      if (ticket !== revision) return null
      const grpCol = p === 6 ? val('cmp-group-' + item.id) : null
      return analyze(item, p, genes, grpCol)
    }))
    if (ticket !== revision) return

    if (p === 6 && terms.length && analysis.every(a => a.plots.every(pl => pl.traces.length === 0))) {
      throw Error('None of the entered gene symbols were found in the selected datasets.')
    }

    rows = analysis.flatMap(a => a.results)
    let charts
    if (p === 6) {
      const nPlots = Math.max(...analysis.map(a => a.plots.length))
      charts = []
      for (let i = 0; i < nPlots; i++) {
        for (const a of analysis) if (a.plots[i]) charts.push(a.plots[i])
      }
    } else {
      charts = analysis[0].plots
    }

    const cols = p === 6 ? Math.min(3, list.length) : Math.min(charts.length, Math.max(1, Math.min(6, num('cols'))))
    $('charts').style.gridTemplateColumns = `repeat(${cols},minmax(0,1fr))`

    const totalScatter = charts.filter(c => c.isScatter).length
    const useSnapshot = totalScatter > MAX_LIVE_WEBGL
    let liveWebGLCount = 0

    for (const [j, chart] of charts.entries()) {
      if (ticket !== revision) return
      $('status').textContent = `Drawing ${j + 1} / ${charts.length}`
      const article = document.createElement('article')
      $('charts').append(article)
      const layout = makeLayout(chart, p === 0)
      renderedCharts.push({ chart, layout })
      if (chart.isScatter && useSnapshot) {
        await renderStaticSnapshot(article, chart, layout)
      } else {
        const plot = document.createElement('div')
        plot.className = 'plot'
        article.append(plot)
        if (chart.isScatter) liveWebGLCount++
        await Plotly.newPlot(plot, chart.traces, layout, {
          responsive: true,
          scrollZoom: true,
          displaylogo: false,
          staticPlot: val('display') === 'Static',
        })
      }
    }
    if (ticket !== revision) return
    if (p === 0) {
      await renderOverviewPies(d, ticket)
      if (ticket !== revision) return
    }

    const notes = [...analysis.flatMap(a => a.notes), ...resolveNotes]
    if (useSnapshot) notes.push(`High-DPI WebGL snapshot mode active (${totalScatter} scatter panels) to keep browser responsive.`)
    if (p === 6) notes.push(`Unified CP10K + log1p normalization · ${format(orthos.n_pairs)} 1:1 MGI human–mouse orthologs loaded.`)
    $('status').textContent = unique(notes).join('  ·  ')
    $('downloads').hidden = $('table').hidden = false
    $('filter').value = ''
    tablePage = 0
    showRows()
  } catch (error) {
    if (ticket === revision) $('status').textContent = error.message
  }
}

function showRows() {
  const q = val('filter').toLowerCase()
  const data = q ? rows.filter(r => Object.values(r).some(v => String(v).toLowerCase().includes(q))) : rows
  tablePage = Math.max(0, Math.min(tablePage, Math.ceil(data.length / 15) - 1))
  const keys = Object.keys(rows[0] || {})
  $('rows').innerHTML = '<table><tr>' + keys.map(k => '<th>' + k + '</th>').join('') + '</tr>' +
    data.slice(tablePage * 15, tablePage * 15 + 15).map(r => '<tr>' + keys.map(k => '<td>' + escapeHTML(r[k]) + '</td>').join('') + '</tr>').join('') +
    '</table>'
  $('page').textContent = (tablePage + 1) + ' / ' + Math.max(1, Math.ceil(data.length / 15))
}

$('prev').onclick = () => { tablePage--; showRows() }
$('next').onclick = () => { tablePage++; showRows() }
$('filter').oninput = () => { tablePage = 0; showRows() }
$('genes').oninput = () => {
  if (!current) return
  const parts = val('genes').split(/[\s,;]+/)
  const q = parts.pop().toUpperCase()
  if (!q) { $('suggestions').replaceChildren(); return }
  $('suggestions').replaceChildren(
    ...current.genes.filter((g, i) => current.upper[i].startsWith(q)).slice(0, 24).map(g => new Option('', [...parts, g].join(', ')))
  )
}
$('genes').onkeydown = e => { if (e.key === 'Enter') render() }
$('toggle').onclick = () => {
  $('workspace').classList.toggle('closed')
  document.querySelectorAll('article > .plot, .pie-plot').forEach(el => Plotly.Plots.resize(el))
}
$('generate').onclick = $('dataset').onchange = window.onhashchange = render

function download(blob, name) {
  const link = document.createElement('a')
  link.href = URL.createObjectURL(blob)
  link.download = name
  link.click()
  setTimeout(() => URL.revokeObjectURL(link.href), 30000)
}

async function exportCharts(ext) {
  const name = val('filename') || 'ENS-Atlas'
  if (ext === 'csv') {
    if (!rows.length) throw Error('No tabular data available to export.')
    const keys = Object.keys(rows[0])
    const quote = x => Number.isNaN(x) ? '' : '"' + String(x).replaceAll('"', '""') + '"'
    const csv = [keys.join(','), ...rows.map(r => keys.map(k => quote(r[k])).join(','))]
    return download(new Blob([csv.join('\r\n')], { type: 'text/csv' }), name + '.csv')
  }
  const width = num('width'), height = num('height'), dpi = num('dpi')
  if (width < 2 || height < 2 || width > 36 || height > 36 || dpi < 72 || dpi > 600 || width * height * dpi * dpi > 45000000) {
    throw Error('Choose smaller dimensions or adjust DPI (72–600).')
  }
  const pdf = ext === 'pdf' ? new jspdf.jsPDF({ orientation: width > height ? 'landscape' : 'portrait', unit: 'in', format: [width, height] }) : null
  const articles = [...document.querySelectorAll('#charts > article')]
  const images = []
  let stage = $('webgl-stage')
  for (const [i, item] of renderedCharts.entries()) {
    const livePlot = articles[i]?.querySelector('.plot')
    let url
    if (livePlot) {
      url = await Plotly.toImage(livePlot, { format: ext === 'svg' ? 'svg' : 'png', width: Math.round(width * 96), height: Math.round(height * 96), scale: ext === 'svg' ? 1 : dpi / 96 })
    } else {
      if (!stage) {
        stage = document.createElement('div')
        stage.id = 'webgl-stage'
        stage.style.cssText = 'position:fixed;left:0;top:0;opacity:0;z-index:-1;width:960px;height:600px;pointer-events:none'
        document.body.append(stage)
      }
      await Plotly.newPlot(stage, item.chart.traces, item.layout, { displaylogo: false, staticPlot: true })
      url = await Plotly.toImage(stage, { format: ext === 'svg' ? 'svg' : 'png', width: Math.round(width * 96), height: Math.round(height * 96), scale: ext === 'svg' ? 1 : dpi / 96 })
      Plotly.purge(stage)
    }
    if (pdf) {
      if (i) pdf.addPage()
      pdf.addImage(url, 'PNG', 0, 0, width, height)
    } else {
      images.push(url)
    }
  }
  if (pdf) return pdf.save(name + '.pdf')
  if (images.length === 1) return download(await (await fetch(images[0])).blob(), name + '.' + ext)
  const cols = Math.min(images.length, parseInt(getComputedStyle($('charts')).gridTemplateColumns.split(' ').length))
  const w = width * (ext === 'svg' ? 96 : dpi), h = height * (ext === 'svg' ? 96 : dpi)
  const W = w * cols, H = h * Math.ceil(images.length / cols)
  if (ext === 'svg') {
    const body = images.map((url, i) => `<image x="${(i % cols) * w}" y="${Math.floor(i / cols) * h}" width="${w}" height="${h}" href="${url.replaceAll('&', '&amp;').replaceAll('"', '&quot;')}"/>`).join('')
    download(new Blob([`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}">${body}</svg>`], { type: 'image/svg+xml' }), name + '.svg')
  } else {
    if (W * H > 100000000 || H > 32000 || W > 32000) throw Error('Reduce dimensions or DPI for the combined image.')
    const canvas = document.createElement('canvas')
    canvas.width = W
    canvas.height = H
    const ctx = canvas.getContext('2d')
    for (const [i, url] of images.entries()) {
      const img = new Image()
      img.src = url
      await img.decode()
      ctx.drawImage(img, (i % cols) * w, Math.floor(i / cols) * h, w, h)
    }
    canvas.toBlob(blob => download(blob, name + '.png'))
  }
}

$('downloads').onclick = async e => {
  if (e.target.tagName !== 'BUTTON') return
  const btn = e.target
  btn.disabled = true
  try { await exportCharts(btn.textContent.toLowerCase()) }
  catch (error) { $('status').textContent = error.message }
  finally { btn.disabled = false }
}

async function boot() {
  try {
    manifest = await loadManifest()
    orthos = await loadOrthologs()
    $('site-title').textContent = manifest.title || 'ENS-Atlas'
    $('dataset').replaceChildren(...manifest.datasets.map(ds => new Option(ds.name, ds.id)))
    await render()
  } catch (error) {
    $('status').textContent = 'Failed to initialize ENS-Atlas: ' + error.message
  }
}

boot()

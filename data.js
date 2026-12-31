const $ = id => document.getElementById(id)
const val = id => $(id).value
const num = id => Number(val(id))
const on = id => $(id).checked
const unique = values => [...new Set(values)]
const selected = id => Array.from($(id).selectedOptions, o => o.value)
const pages = ['Overview', 'UMAP Explorer', 'FeaturePlot', 'DotPlot', 'ViolinPlot', 'Cell Composition', 'Dataset Comparison']
const datasets = new Map()
const blocks = new Map()
let manifestCache = null
let orthologCache = null

const format = n => n.toLocaleString('en-US')
const escapeHTML = value => String(value).replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;')
const cellName = (d, i) => d.id + '-' + String(i + 1).padStart(5, '0')

async function fetchFile(path) {
  const response = await fetch('data/' + path)
  if (!response.ok) throw Error('Could not load ' + path + '. Please retry.')
  return response
}

async function loadManifest() {
  if (!manifestCache) {
    manifestCache = await (await fetchFile('manifest.json')).json()
  }
  return manifestCache
}

async function loadOrthologs() {
  if (!orthologCache) {
    const m = await loadManifest()
    if (m.orthologs) {
      const raw = await (await fetchFile(m.orthologs)).json()
      const h2mUpper = new Map()
      const m2hUpper = new Map()
      for (const [h, ms] of Object.entries(raw.h2m || {})) h2mUpper.set(h.toUpperCase(), [h, ms])
      for (const [ms, h] of Object.entries(raw.m2h || {})) m2hUpper.set(ms.toUpperCase(), [ms, h])
      orthologCache = { ...raw, h2mUpper, m2hUpper }
    } else {
      orthologCache = { h2m: {}, m2h: {}, h2mUpper: new Map(), m2hUpper: new Map(), n_pairs: 0 }
    }
  }
  return orthologCache
}

async function dataset(id) {
  if (datasets.has(id)) return datasets.get(id)
  const d = await (await fetchFile(id + '.json')).json()
  d.id = id
  const nCells = d.n_cells || d.columns[d.celltype].codes.length
  d.n_cells = nCells
  for (const field of Object.values(d.columns)) {
    field.labels = [].concat(field.labels)
    field.values = field.codes.map(i => field.labels[i])
  }
  d.indices = Array.from({ length: nCells }, (_, i) => i)
  d.geneMap = new Map()
  d.upper = d.genes.map(g => g.toUpperCase())
  d.upperMap = new Map()
  for (let i = 0; i < d.genes.length; i++) {
    d.geneMap.set(d.genes[i], i)
    const u = d.upper[i]
    d.upperMap.set(u, d.upperMap.has(u) ? -1 : i)
  }
  datasets.set(id, d)
  return d
}

function resolveGene(d, term, orthos = null, allowMissing = false) {
  const exact = d.geneMap.get(term)
  if (exact !== undefined) return { index: exact, name: d.genes[exact], query: term, mode: 'exact', note: null }

  const key = term.toUpperCase()
  if (orthos) {
    if (d.species === 'mouse') {
      const hit = orthos.h2mUpper.get(key)
      if (hit) {
        const idx = d.geneMap.get(hit[1])
        if (idx !== undefined) {
          const renamed = hit[1].toUpperCase() !== key
          return {
            index: idx,
            name: hit[1],
            query: term,
            mode: 'ortholog',
            note: renamed ? `${term} → ${hit[1]} (1:1 MGI ortholog)` : null,
          }
        }
      }
    } else if (d.species === 'human') {
      const hit = orthos.m2hUpper.get(key)
      if (hit) {
        const idx = d.geneMap.get(hit[1])
        if (idx !== undefined) {
          const renamed = hit[1].toUpperCase() !== key
          return {
            index: idx,
            name: hit[1],
            query: term,
            mode: 'ortholog',
            note: renamed ? `${term} → ${hit[1]} (1:1 MGI ortholog)` : null,
          }
        }
      }
    }
  }

  const ci = d.upperMap.get(key)
  if (ci !== undefined && ci >= 0) {
    const matched = d.genes[ci]
    return {
      index: ci,
      name: matched,
      query: term,
      mode: 'case',
      note: d.species === 'mouse' && term === term.toUpperCase() && matched !== term
        ? `${term} → ${matched} (symbol match, not in 1:1 MGI table)`
        : null,
    }
  }

  if (allowMissing) {
    return { index: -1, name: term, query: term, mode: 'missing', note: `${term} not detected in ${d.name}` }
  }
  throw Error('Missing or ambiguous gene in ' + d.name + ': ' + term)
}

async function fetchBlock(path) {
  if (!blocks.has(path)) {
    if (blocks.size >= 24) blocks.delete(blocks.keys().next().value)
    blocks.set(
      path,
      fetchFile(path).then(r => new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer())
    )
  }
  try {
    return await blocks.get(path)
  } catch (error) {
    blocks.delete(path)
    throw error
  }
}

async function expression(d, resolved) {
  const index = typeof resolved === 'number' ? resolved : resolved.index
  const query = typeof resolved === 'number' ? d.genes[index] : resolved.query
  if (index < 0) return { name: query, query, missing: true, values: null }

  const path = d.id + '-' + Math.floor(index / d.chunk) + '.bin'
  const buf = await fetchBlock(path)
  const u8 = new Uint8Array(buf)
  const view = new DataView(buf)
  const local = index % d.chunk

  // ENS2 binary format: 'ENS2' + uint16 count + uint32[count+1] offsets
  if (u8[0] === 0x45 && u8[1] === 0x4e && u8[2] === 0x53 && u8[3] === 0x32) {
    const count = view.getUint16(4, true)
    if (local >= count) throw Error('Shard index out of range for ' + d.genes[index])
    let pos = view.getUint32(6 + 4 * local, true)
    const end = view.getUint32(6 + 4 * (local + 1), true)
    const mask = view.getUint16(pos, true)
    const nnz = view.getUint32(pos + 2, true)
    const vmax = view.getFloat32(pos + 6, true)
    pos += 10

    const values = new Float32Array(d.n_cells)
    if (d.layers && d.layers.length) {
      values.fill(NaN)
      d.layers.forEach((cells, k) => {
        if (mask & (1 << k)) for (const i of cells) values[i] = 0
      })
    } else if (!(mask & 1)) {
      values.fill(NaN)
    }

    if (nnz > 0) {
      const rowIdx = new Uint32Array(nnz)
      let acc = 0
      for (let j = 0; j < nnz; j++) {
        let delta = 0, shift = 0, b
        do {
          b = u8[pos++]
          delta |= (b & 0x7f) << shift
          shift += 7
        } while (b & 0x80)
        acc += delta
        rowIdx[j] = acc
      }
      const scale = vmax / 255
      for (let j = 0; j < nnz; j++) {
        values[rowIdx[j]] = u8[pos + j] * scale
      }
      if (pos + nnz !== end) throw Error('Corrupt shard record for ' + d.genes[index])
    }
    return { name: d.genes[index], query, missing: false, values }
  }

  // Legacy v1 fallback
  let pos = 0
  for (let j = 0; j < local; j++) pos += 4 + 6 * view.getUint16(pos + 2, true)
  const mask = view.getUint16(pos, true), n = view.getUint16(pos + 2, true)
  const values = new Float32Array(d.n_cells).fill(NaN)
  if (d.layers) {
    d.layers.forEach((cells, k) => {
      if (mask & (1 << k)) for (const i of cells) values[i] = 0
    })
  }
  pos += 4
  for (let j = 0; j < n; j++) values[view.getUint16(pos + 2 * j, true)] = view.getFloat32(pos + 2 * n + 4 * j, true)
  return { name: d.genes[index], query, missing: false, values }
}

function splitCells(indices, field) {
  const result = new Map()
  for (const i of indices) {
    const key = field ? field.values[i] : 'All cells'
    if (!result.has(key)) result.set(key, [])
    result.get(key).push(i)
  }
  return result
}

function summarize(d, panels, field, genes) {
  const rows = []
  for (const g of genes) {
    if (g.missing) continue
    const batch = []
    for (const [panel, ids] of panels) {
      for (const [group, cells] of splitCells(ids, field)) {
        let n = 0, positive = 0, total = 0
        for (const i of cells) {
          const x = g.values[i]
          if (!Number.isFinite(x)) continue
          n++
          total += Math.expm1(x)
          if (x > 0) positive++
        }
        batch.push({
          dataset: d.name,
          gene: g.name,
          panel,
          group,
          cells: n,
          selected: cells.length,
          average: n ? total / n : NaN,
          percent: n ? 100 * positive / n : NaN,
        })
      }
    }
    if (on('scaled')) {
      const logs = batch.map(r => Math.log1p(r.average)).filter(Number.isFinite)
      const mean = logs.reduce((a, b) => a + b, 0) / logs.length
      const sd = logs.length > 1 ? Math.sqrt(logs.reduce((a, b) => a + (b - mean) ** 2, 0) / (logs.length - 1)) : 0
      for (const r of batch) r.scaled = sd ? Math.max(-2.5, Math.min(2.5, (Math.log1p(r.average) - mean) / sd)) : NaN
    }
    rows.push(...batch)
  }
  return rows
}

const $ = id => document.getElementById(id)
const val = id => $(id).value
const num = id => Number(val(id))
const on = id => $(id).checked
const unique = values => [...new Set(values)]
const selected = id => Array.from($(id).selectedOptions,o=>o.value)
const pages = ['Overview','UMAP Explorer','FeaturePlot','DotPlot','ViolinPlot','Cell Composition','Dataset Comparison']
const datasets = new Map()
const blocks = new Map()
const format = n => n.toLocaleString('en-US')
const escapeHTML = value => String(value).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;')
const cellName = (d,i) => d.id+'-'+String(i+1).padStart(5,'0')
async function fetchFile(path){
  const response = await fetch('data/'+path)
  if(!response.ok) throw Error('Could not load '+path+'. Please retry.')
  return response
}
async function dataset(id){
  if(datasets.has(id)) return datasets.get(id)
  const d = await (await fetchFile(id+'.json')).json()
  d.id=id
  for(const field of Object.values(d.columns)){
    field.labels=[].concat(field.labels)
    field.values=field.codes.map(i=>field.labels[i])
  }
  d.indices=d.columns[d.celltype].codes.map((_,i)=>i)
  d.upper=d.genes.map(g=>g.toUpperCase())
  datasets.set(id,d)
  return d
}
function resolve(d,term){
  const exact=d.genes.indexOf(term)
  if(exact>=0) return exact
  const key=term.toUpperCase(), i=d.upper.indexOf(key)
  if(i<0 || d.upper.lastIndexOf(key)!==i) throw Error('Missing or ambiguous gene in '+d.name+': '+term)
  return i
}
async function expression(d,index){
  const path=d.id+'-'+Math.floor(index/d.chunk)+'.bin'
  if(!blocks.has(path)){
    if(blocks.size>=16) blocks.delete(blocks.keys().next().value)
    blocks.set(path,fetchFile(path).then(r=>new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer()))
  }
  let bytes
  try { bytes=new DataView(await blocks.get(path)) }
  catch(error){blocks.delete(path);throw error}
  let pos=0
  for(let j=0;j<index%d.chunk;j++) pos+=4+6*bytes.getUint16(pos+2,true)
  const mask=bytes.getUint16(pos,true), n=bytes.getUint16(pos+2,true)
  const values=new Float32Array(d.indices.length).fill(NaN)
  d.layers.forEach((cells,k)=>{
    if(mask & (1<<k)) for(const i of cells) values[i]=0
  })
  pos+=4
  for(let j=0;j<n;j++) values[bytes.getUint16(pos+2*j,true)]=bytes.getFloat32(pos+2*n+4*j,true)
  return {name:d.genes[index],values}
}
function splitCells(indices,field){
  const result=new Map()
  for(const i of indices){
    const key=field?field.values[i]:'All cells'
    if(!result.has(key)) result.set(key,[])
    result.get(key).push(i)
  }
  return result
}
function summarize(d,panels,field,genes){
  const rows=[]
  for(const g of genes){
    const batch=[]
    for(const [panel,ids] of panels){
      for(const [group,cells] of splitCells(ids,field)){
        let n=0,positive=0,total=0
        for(const i of cells){
          const x=g.values[i]
          if(!Number.isFinite(x)) continue
          n++
          total+=Math.expm1(x)
          if(x>0) positive++
        }
        batch.push({dataset:d.name,gene:g.name,panel,group,cells:n,selected:cells.length,average:total/n,percent:100*positive/n})
      }
    }
    if(on('scaled')){
      const logs=batch.map(r=>Math.log1p(r.average)).filter(Number.isFinite)
      const mean=logs.reduce((a,b)=>a+b,0)/logs.length
      const sd=Math.sqrt(logs.reduce((a,b)=>a+(b-mean)**2,0)/(logs.length-1))
      for(const r of batch) r.scaled=sd?Math.max(-2.5,Math.min(2.5,(Math.log1p(r.average)-mean)/sd)):NaN
    }
    rows.push(...batch)
  }
  return rows
}

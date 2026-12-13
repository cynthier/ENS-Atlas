let current, revision=0, rows=[], tablePage=0
function options(id,items,choice){
  $(id).replaceChildren(...items.map(x=>new Option(x||'None',x)))
  if(choice!==undefined) $(id).value=choice
}
function multi(parent,id,label,items){
  const node=document.createElement('label')
  node.textContent=label
  const select=document.createElement('select')
  select.multiple=true
  select.id=id
  node.append(select)
  $(parent).append(node)
  options(id,items)
}
function configure(d){
  current=d
  const fields=Object.keys(d.columns)
  options('group',fields,d.celltype)
  options('split',['',...fields],'')
  options('embedding',Object.keys(d.embeddings),d.reduction)
  $('filters').innerHTML='<small>Ctrl / Cmd-click to toggle. Empty includes all.</small>'
  for(const n of [d.celltype,d.sample,d.group,d.time].filter(Boolean)) multi('filters','filter-'+n,n,d.columns[n].labels)
  $('facts').querySelector('p').textContent='RNA · '+Object.keys(d.embeddings).join(', ')+' · '+d.time+' — '+d.columns[d.time].labels.join(', ')+(d.group?' · '+d.columns[d.group].labels.join(', '):' · Sample labels mix tissue and age.')
}
function overview(d){
  const stats={Cells:d.indices.length,Genes:d.genes.length,'Cell types':d.columns[d.celltype].labels.length,'Sample labels':d.columns[d.sample].labels.length}
  $('stats').innerHTML=Object.entries(stats).map(([k,v])=>'<div>'+k+'<strong>'+format(v)+'</strong></div>').join('')
  $('distributions').innerHTML=[d.celltype,d.sample,d.group].filter(Boolean).map(n=>{
    const counts=[...splitCells(d.indices,d.columns[n])].sort((a,b)=>b[1].length-a[1].length)
    return '<div><strong>'+escapeHTML(n)+' distribution</strong><table>'+counts.map(([k,v])=>'<tr><td>'+escapeHTML(k)+'</td><td>'+format(v.length)+'</td></tr>').join('')+'</table></div>'
  }).join('')
}
function analyze(d,p,genes){
  const field=d.columns[p===0||p===6?d.celltype:val('group')]
  const red=p===0||p===6?d.reduction:val('embedding')
  let ids=d.indices
  const filters=p===6?[$('types-'+d.id)]:p===0?[]:document.querySelectorAll('#filters select')
  for(const element of filters){
    const values=selected(element.id)
    const f=d.columns[p===6?d.celltype:element.id.slice(7)]
    if(values.length) ids=ids.filter(i=>values.includes(f.values[i]))
  }
  if(!ids.length) throw Error('No cells match these filters.')
  const panels=splitCells(ids,p===0||p===6?null:d.columns[val('split')])
  const plots=[],results=[],notes=[d.name+' · '+format(ids.length)+' cells']
  if(p===0) overview(d)
  if(p===5) return {plots:[composition(d,panels,field,results)],results,notes:[...notes,'Percent denominator: all selected cells in each stratum.']}
  if(p===3||p===6){
    const summary=summarize(d,panels,field,genes)
    results.push(...summary)
    for(const key of panels.keys()) plots.push(dotPlot(summary,key,d.name+' · '+key))
    notes.push('Dot area = % expressing. Color = '+(on('scaled')?'scaled average.':'mean expm1(RNA data).'))
  }
  if(p===2||p===6) notes.push(on('shared')?'Shared gene scale.':'Separate gene scales, shared across splits.')
  if(p!==3){
    const shared=genes.length&&on('shared')?bounds(genes,ids):null
    const maps=[]
    for(const g of genes.length?genes:[null]){
      const limits=g&&(shared||bounds([g],ids))
      const measured=g?ids.map(i=>g.values[i]).filter(Number.isFinite):[]
      const range=[0,Math.max(1,...measured)*1.05]
      if(g&&measured.length<ids.length) notes.push(g.name+' · '+format(ids.length-measured.length)+' unmeasured')
      for(const [key,cells] of panels){
        const title=[d.name,g?.name,key==='All cells'?null:key].filter(Boolean).join(' · ')
        if(p===4){
          const sizes=[...splitCells(cells,field).values()].map(v=>v.filter(i=>Number.isFinite(g.values[i])).length)
          if(Math.min(...sizes)<5) notes.push(g.name+' · '+key+' has groups with fewer than five measured cells.')
          maps.push(violinPlot(cells,field,g,title,range))
        }else maps.push(mapPlot(d,cells,field,red,g,limits,title))
        if(p!==6) for(const i of cells){
          const row={cell:cellName(d,i),group:field.values[i],panel:key}
          if(p!==4) [row.x,row.y]=d.embeddings[red][i]
          if(g) Object.assign(row,{gene:g.name,expression:g.values[i]})
          results.push(row)
        }
      }
    }
    plots.unshift(...maps)
  }
  return {plots,results,notes}
}
async function render(){
  const ticket=++revision
  const p=Math.max(0,pages.indexOf(decodeURIComponent(location.hash.slice(1))))
  document.querySelector('h1').textContent=pages[p]
  document.querySelector('nav').innerHTML=pages.map((name,i)=>'<a class="'+(p===i?'active':'')+'" href="#'+encodeURIComponent(name)+'">'+name+'</a>').join('')
  document.querySelectorAll('[data-pages]').forEach(el=>el.hidden=!el.dataset.pages.includes(p))
  $('dataset').parentNode.hidden=p===6
  $('facts').hidden=p!==0
  $('downloads').hidden=$('table').hidden=true
  $('status').textContent='Loading cells…'
  for(const el of document.querySelectorAll('article > .plot')) Plotly.purge(el)
  for(const id of ['charts','stats','distributions','rows','subtitle']) $(id).replaceChildren()
  try{
    const d=await dataset(val('dataset'))
    if(ticket!==revision) return
    if(current!==d) configure(d)
    const list=p===6?await Promise.all(['human','mouse'].map(dataset)):[d]
    if(ticket!==revision) return
    if(p===6&&!$('compare').children.length) for(const item of list) multi('compare','types-'+item.id,item.name+' cell types',item.columns[item.celltype].labels)
    const terms=[2,3,4,6].includes(p)?unique(val('genes').split(/[\s,;]+/).filter(Boolean)):[]
    if([2,3,4,6].includes(p)&&(!terms.length||terms.length>12)) throw Error('Enter one to twelve gene symbols.')
    $('subtitle').textContent=list.map(x=>x.name).join(' / ')+(terms.length?' · RNA / data':'')
    const analysis=await Promise.all(list.map(async item=>{
      const genes=await Promise.all(unique(terms.map(t=>resolve(item,t))).map(i=>expression(item,i)))
      if(ticket===revision) return analyze(item,p,genes)
    }))
    if(ticket!==revision) return
    rows=analysis.flatMap(a=>a.results)
    const charts=p===6?analysis[0].plots.flatMap((v,i)=>[v,analysis[1].plots[i]]):analysis[0].plots
    const cols=p===6?2:Math.min(charts.length,Math.max(1,Math.min(6,num('cols'))))
    $('charts').style.gridTemplateColumns='repeat('+cols+',minmax(0,1fr))'
    for(const [j,chart] of charts.entries()){
      if(ticket!==revision) return
      $('status').textContent='Drawing '+(j+1)+' / '+charts.length
      const article=document.createElement('article')
      const plot=document.createElement('div')
      plot.className='plot'
      article.append(plot)
      $('charts').append(article)
      if(charts.length>5) for(const t of chart.traces) if(t.type==='scattergl') t.type='scatter'
      const layout={title:{text:chart.title,font:{size:15}},font:{family:'Arial',color:'#183b41'},margin:{l:64,r:28,t:50,b:58},height:Math.max(330,num('height')*86),showlegend:on('legend'),...chart.layout}
      await Plotly.newPlot(plot,chart.traces,layout,{responsive:true,scrollZoom:true,displaylogo:false,staticPlot:val('display')==='Static'})
    }
    if(ticket!==revision) return
    const notes=analysis.flatMap(a=>a.notes)
    if(terms.length&&list.some(item=>item.id==='human')) notes.push('Human normalization history is undocumented.')
    if(p===6) notes.push('Scales, sequencing depth and annotations differ. Matching symbols do not establish orthology.')
    $('status').textContent=unique(notes).join('  ·  ')
    $('downloads').hidden=$('table').hidden=false
    $('filter').value=''
    tablePage=0
    showRows()
  }catch(error){
    if(ticket===revision) $('status').textContent=error.message
  }
}
function showRows(){
  const q=val('filter').toLowerCase()
  const data=q?rows.filter(r=>Object.values(r).some(v=>String(v).toLowerCase().includes(q))):rows
  tablePage=Math.max(0,Math.min(tablePage,Math.ceil(data.length/15)-1))
  const keys=Object.keys(rows[0]||{})
  $('rows').innerHTML='<table><tr>'+keys.map(k=>'<th>'+k+'</th>').join('')+'</tr>'+data.slice(tablePage*15,tablePage*15+15).map(r=>'<tr>'+keys.map(k=>'<td>'+escapeHTML(r[k])+'</td>').join('')+'</tr>').join('')+'</table>'
  $('page').textContent=(tablePage+1)+' / '+Math.max(1,Math.ceil(data.length/15))
}
$('prev').onclick=()=>{tablePage--;showRows()}
$('next').onclick=()=>{tablePage++;showRows()}
$('filter').oninput=()=>{tablePage=0;showRows()}
$('genes').oninput=()=>{
  if(!current) return
  const parts=val('genes').split(/[\s,;]+/)
  const q=parts.pop().toUpperCase()
  $('suggestions').replaceChildren(...current.genes.filter((g,i)=>current.upper[i].startsWith(q)).slice(0,24).map(g=>new Option('',[...parts,g].join(', '))))
}
$('genes').onkeydown=e=>{if(e.key==='Enter')render()}
$('toggle').onclick=()=>{
  $('workspace').classList.toggle('closed')
  document.querySelectorAll('article > .plot').forEach(el=>Plotly.Plots.resize(el))
}
$('generate').onclick=$('dataset').onchange=window.onhashchange=render
render()
function download(blob,name){
  const link=document.createElement('a')
  link.href=URL.createObjectURL(blob)
  link.download=name
  link.click()
  setTimeout(()=>URL.revokeObjectURL(link.href),30000)
}
async function exportCharts(ext){
  const name=val('filename')||'ENCC'
  if(ext==='csv'){
    const keys=Object.keys(rows[0])
    const quote=x=>Number.isNaN(x)?'':'"'+String(x).replaceAll('"','""')+'"'
    const csv=[keys.join(','),...rows.map(r=>keys.map(k=>quote(r[k])).join(','))]
    return download(new Blob([csv.join('\r\n')],{type:'text/csv'}),name+'.csv')
  }
  const width=num('width'),height=num('height'),dpi=num('dpi')
  if(width<2||height<2||width>36||height>36||dpi<72||dpi>600||width*height*dpi*dpi>45000000) throw Error('Choose smaller dimensions or adjust DPI (72–600).')
  const pdf=ext==='pdf'?new jspdf.jsPDF({orientation:width>height?'landscape':'portrait',unit:'in',format:[width,height]}):null
  const plots=[...document.querySelectorAll('article > .plot')]
  const images=[]
  for(const [i,plot] of plots.entries()){
    const url=await Plotly.toImage(plot,{format:ext==='svg'?'svg':'png',width:Math.round(width*96),height:Math.round(height*96),scale:ext==='svg'?1:dpi/96})
    if(pdf){
      if(i) pdf.addPage()
      pdf.addImage(url,'PNG',0,0,width,height)
    }else images.push(url)
  }
  if(pdf) return pdf.save(name+'.pdf')
  if(images.length===1) return download(await (await fetch(images[0])).blob(),name+'.'+ext)
  const cols=Math.min(images.length,parseInt(getComputedStyle($('charts')).gridTemplateColumns.split(' ').length))
  const w=width*(ext==='svg'?96:dpi),h=height*(ext==='svg'?96:dpi)
  const W=w*cols,H=h*Math.ceil(images.length/cols)
  if(ext==='svg'){
    const body=images.map((url,i)=>'<image x="'+(i%cols*w)+'" y="'+(Math.floor(i/cols)*h)+'" width="'+w+'" height="'+h+'" href="'+url.replaceAll('&','&amp;').replaceAll('"','&quot;')+'"/>').join('')
    download(new Blob(['<svg xmlns="http://www.w3.org/2000/svg" width="'+W+'" height="'+H+'">'+body+'</svg>'],{type:'image/svg+xml'}),name+'.svg')
  }else{
    if(W*H>100000000||H>32000||W>32000) throw Error('Reduce dimensions or DPI for the combined image.')
    const canvas=document.createElement('canvas')
    canvas.width=W
    canvas.height=H
    const ctx=canvas.getContext('2d')
    for(const [i,url] of images.entries()){
      const img=new Image()
      img.src=url
      await img.decode()
      ctx.drawImage(img,i%cols*w,Math.floor(i/cols)*h,w,h)
    }
    canvas.toBlob(blob=>download(blob,name+'.png'))
  }
}
$('downloads').onclick=async e=>{
  if(e.target.tagName!=='BUTTON') return
  const btn=e.target
  btn.disabled=true
  try{await exportCharts(btn.textContent.toLowerCase())}
  catch(error){$('status').textContent=error.message}
  finally{btn.disabled=false}
}


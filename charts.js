const colors=['#da5272','#ad7521','#789500','#3a9b43','#00a977','#008b95','#3089ce','#7866d3','#bd52b3','#d76136','#9f6043','#467661','#41689c','#684790','#bf819d','#948134','#503785','#3885aa','#5d9394','#ea9164']
const color=(field,k)=>colors[field.labels.indexOf(k)%colors.length]
const median=values=>quantile(values.sort((a,b)=>a-b),.5)
function quantile(a,q){
  const i=q*(a.length-1), j=Math.floor(i)
  return a[j]+(i-j)*(a[Math.ceil(i)]-a[j])
}
function bounds(genes,ids){
  const a=genes.flatMap(g=>ids.map(i=>g.values[i]).filter(Number.isFinite)).sort((a,b)=>a-b)
  if(!a.length) return [0,1]
  const min=val('min')===''?quantile(a,num('low')/100):num('min')
  const max=val('max')===''?quantile(a,num('high')/100):num('max')
  if(!Number.isFinite(min+max)||min>max) throw Error('Check cutoff and percentile limits.')
  return [min,max===min?min+1:max]
}
function mapPlot(d,ids,field,red,g,limits,title){
  const xy=d.embeddings[red]
  const groups=g?new Map([['Measured',ids.filter(i=>Number.isFinite(g.values[i]))],['Unmeasured',ids.filter(i=>!Number.isFinite(g.values[i]))]]):splitCells(ids,field)
  const traces=[],annotations=[]
  for(const [k,cells] of groups){
    if(!cells.length) continue
    const measured=g&&k==='Measured'
    if(measured&&on('order')) cells.sort((i,j)=>g.values[i]-g.values[j])
    const x=cells.map(i=>xy[i][0]),y=cells.map(i=>xy[i][1])
    const marker={size:num('size'),opacity:num('opacity'),color:g?'#ccd1d4':color(field,k)}
    if(measured) Object.assign(marker,{color:cells.map(i=>g.values[i]),colorscale:val('palette'),cmin:limits[0],cmax:limits[1],showscale:on('legend'),colorbar:{title:'RNA',thickness:14}})
    traces.push({type:'scattergl',mode:'markers',name:k,x,y,marker,showlegend:!g||!measured,
      text:cells.map(i=>cellName(d,i)+'<br>'+field.values[i]+(g?'<br>'+g.name+' · '+(measured?g.values[i].toPrecision(4):'Unmeasured'):'')),hoverinfo:'text'})
    if(!g&&on('labels')) annotations.push({x:median([...x]),y:median([...y]),text:k,showarrow:false,bgcolor:'rgba(255,255,255,.7)'})
  }
  return {title,traces,layout:{annotations,xaxis:{title:red+' 1'},yaxis:{title:red+' 2',scaleanchor:'x',scaleratio:1}}}
}
function dotPlot(rows,panel,title){
  const data=rows.filter(r=>r.panel===panel)
  const groups=unique(data.map(r=>r.group)).sort()
  const order=unique([...val('first').split(',').map(s=>s.trim()).filter(s=>groups.includes(s)),...groups])
  const metric=on('scaled')?'scaled':'average'
  const values=rows.map(r=>r[metric]).filter(Number.isFinite)
  const lo=values.length?Math.min(...values):0,hi=values.length?Math.max(...values):1
  const horizontal=on('flip')?'group':'gene',vertical=on('flip')?'gene':'group'
  const axis=k=>({type:'category',categoryorder:'array',categoryarray:k==='group'?order:unique(data.map(r=>r.gene)),automargin:true})
  const traces=[]
  for(const valid of [true,false]){
    const part=data.filter(r=>Number.isFinite(r[metric])===valid && r.cells)
    if(!part.length) continue
    traces.push({type:'scatter',mode:'markers',showlegend:false,x:part.map(r=>r[horizontal]),y:part.map(r=>r[vertical]),
      marker:{size:part.map(r=>num('dots')*Math.sqrt(r.percent/100)),symbol:val('shape'),color:valid?part.map(r=>r[metric]):'#bbb',
        cmin:lo,cmax:hi===lo?lo+1:hi,colorscale:val('palette'),showscale:valid&&on('legend'),colorbar:{title:on('scaled')?'Scaled mean':'Mean',thickness:13}},
      text:part.map(r=>r.gene+' · '+r.group+'<br>n = '+r.cells+'<br>'+r.percent.toFixed(2)+'% expressing<br>'+metric+' = '+r[metric].toPrecision(4)),hoverinfo:'text'})
  }
  return {title,traces,layout:{xaxis:{...axis(horizontal),tickangle:-num('angle')},yaxis:axis(vertical)}}
}
function violinPlot(ids,field,g,title,range){
  const traces=[]
  for(const [k,cells] of splitCells(ids,field)){
    const y=cells.map(i=>g.values[i]).filter(Number.isFinite)
    if(!y.length) continue
    const name=k+' ('+y.length+')'
    traces.push({type:'violin',x:y.map(()=>name),y,name,width:num('vwidth'),line:{color:color(field,k)},points:on('points')?'all':false,marker:{size:2},box:{visible:on('box')},spanmode:'hard'})
    if(on('median')) traces.push({type:'scatter',mode:'markers',x:[name],y:[median([...y])],marker:{color:'#222',size:6},showlegend:false})
  }
  return {title,traces,layout:{xaxis:{type:'category',tickangle:-45,automargin:true},yaxis:{title:'Stored RNA expression',range}}}
}
function composition(d,panels,field,rows){
  const groups=unique([...panels.values()].flatMap(ids=>ids.map(i=>field.values[i])))
  const pct=val('chart')==='Percentage stacked bar'||val('metric')==='Cell percentage'
  const x=[...panels.keys()]
  const counts=[...panels.values()].map(ids=>splitCells(ids,field))
  const z=groups.map(group=>x.map((panel,j)=>{
    const cells=counts[j].get(group)?.length||0, denominator=panels.get(panel).length, percent=100*cells/denominator
    rows.push({dataset:d.name,panel,group,cells,denominator,percent})
    return pct?percent:cells
  }))
  const heat=val('chart')==='Heatmap'
  const traces=heat?[{type:'heatmap',x,y:groups,z,colorscale:'Viridis',showscale:on('legend')}]:groups.map((name,j)=>({type:'bar',name,x,y:z[j],marker:{color:color(field,name)}}))
  return {title:pct?'Cell percentage within each stratum':'Cell counts',traces,layout:{barmode:val('chart')==='Bar'?'group':'stack',xaxis:{type:'category',automargin:true},yaxis:{automargin:true}}}
}

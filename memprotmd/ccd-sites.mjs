// Site coordinates come from the same RCSB model and assembly as the experimental overlay.
// Keep deposited, assembly and simulation frames separate. PDBe map boxes use deposited Å.
const axes = [0,1,2];
const identity = { rotation:[1,0,0,0,1,0,0,0,1], translation:[0,0,0] };
function apply(t,p) {
  return axes.map(i=>t.translation[i]+p[0]*t.rotation[i]+p[1]*t.rotation[i+3]+p[2]*t.rotation[i+6]);
}
function compose(t,m) {
  const rotation=[];
  for(const j of axes) for(const i of axes) rotation.push(axes.reduce((a,k)=>a+t.rotation[3*k+i]*m[4*j+k],0));
  return {rotation,translation:apply(t,[m[12],m[13],m[14]]),membrane_centre_z:t.membrane_centre_z};
}
function gridKey(p) {return p.map(v=>Math.floor(v/4)).join(',');}
async function lipidGrid(url) {
  const text=await (await fetch(url)).text(), grid=new Map();
  grid.lipids=new Map();
  function add(p,id,chain) {
    if(!grid.lipids.has(chain+id))grid.lipids.set(chain+id,[]);
    grid.lipids.get(chain+id).push(p);
    const key=gridKey(p);
    if(!grid.has(key))grid.set(key,[]);
    grid.get(key).push({p,id,chain});
  }
  for(const l of text.split('\n')) {
    /* a system too long for PDB numbers is rewritten as mmCIF (bigpdb.mjs), its columns in a fixed order */
    const w=/^(ATOM|HETATM) \d+ /.test(l)&&l.includes(' DPP')?l.split(' '):null;
    if(w&&w.length===15) {
      const p=w.slice(8,11).map(Number),id=Number(w[12]),chain=w[13];
      if(!/^DPPC?$/.test(w[4])||/^[HDT]$/.test(w[2])||!p.every(Number.isFinite)||!Number.isInteger(id))continue;
      add(p,id,chain);
      continue;
    }
    if(l.slice(17,20)!=='DPP'||! /^(ATOM  |HETATM)/.test(l)||/^[HDT]$/.test(l.slice(76,78).trim()))continue;
    const p=[30,38,46].map(i=>parseFloat(l.slice(i,i+8)));
    if(!p.every(Number.isFinite))continue;
    const id=parseInt(l.slice(22,26),10),chain=l[21].trim();
    if(!Number.isInteger(id))continue;
    add(p,id,chain);
  }
  return grid;
}
function overlaps(points,grid) {
  const hits={},scores={};
  if(grid?.size)for(const p of points) {
    const seen=new Set();
    const [a,b,c]=p.map(x=>Math.floor(x/4));
    for(let x=a-1;x<=a+1;x++)for(let y=b-1;y<=b+1;y++)for(let z=c-1;z<=c+1;z++){
      const atoms=grid.get([x,y,z].join(','));
      if(!atoms)continue;
      for(const {p:q,id,chain} of atoms){
        const key=chain+id;
        if(seen.has(key)||(q[0]-p[0])**2+(q[1]-p[1])**2+(q[2]-p[2])**2>4)continue;
        seen.add(key);
        hits[key]={label_comp_id:'DPP',auth_seq_id:id};
        if(chain)hits[key].auth_asym_id=chain;
        scores[key]=(scores[key]||0)+1;
      }
    }
  }
  return {hits,scores,lipidAtoms:Object.fromEntries(Object.keys(hits).map(k=>[k,grid.lipids.get(k)]))};
}
async function mapSource(id,method) {
  if(/X-RAY/i.test(method))return 'x-ray/'+id;
  if(!/ELECTRON MICROSCOPY/i.test(method))return null;
  const res=await fetch('https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/'+id,{signal:AbortSignal.timeout(12000)});
  const info=(await res.json())[id][0];
  const refs=(info.related_structures||[]).filter(s=>s.resource==='EMDB'&&/^EMD-\d+$/i.test(s.accession));
  const em=refs.find(s=>/associated EM volume/i.test(s.relationship))||(refs.length===1?refs[0]:null);
  return em?'em/'+em.accession.toLowerCase():null;
}
export async function loadSites(m,id,meta,method) {
  const pl=m.viewer.plugin,lib=window.molstar.lib.structure;
  const t=!m.src.rcsb&&meta?.transform||null;
  const grid=t?await lipidGrid(m.src.url):null;
  let url='https://models.rcsb.org/'+id+'.bcif';
  const res=await fetch(url,{signal:AbortSignal.timeout(45000)});
  if(!res.ok)throw Error('RCSB model unavailable');
  const bytes=await res.arrayBuffer();
  if(pl.isDisposed)throw Error('Closed viewer');
  const data=await pl.builders.data.rawData({data:new Uint8Array(bytes)},{state:{isGhost:true}});
  const sites=[];
  try {
    const traj=await pl.builders.structure.parseTrajectory(data,'mmcif');
    const model=traj.obj.data.representative;
    const base=lib.Structure.ofModel(model);
    const str=t&&meta.assembly_id?await lib.StructureSymmetry.buildAssembly(base,String(meta.assembly_id)).run():base;
    const h=model.atomicHierarchy,xyz=model.atomicConformation;
    const seen=new Set(), labels=new Map();
    for(const u of str.units){
      if(u.kind!==0)continue;
      const op=u.conformation.operator, transform=compose(t||identity,op.matrix);
      const grouped=new Map();
      for(const i of u.elements){
        const ci=h.chainAtomSegments.index[i],entity=model.entities.data.type.value(h.index.getEntityFromChain(ci));
        if(entity!=='non-polymer'&&entity!=='branched')continue;
        const ri=h.residueAtomSegments.index[i];
        if(!grouped.has(ri))grouped.set(ri,[]);
        grouped.get(ri).push(i);
      }
      for(const [ri,indices] of grouped){
        const first=indices[0],ci=h.chainAtomSegments.index[first];
        const code=h.atoms.label_comp_id.value(first);
        const key=ri+'|'+op.name;
        if(seen.has(key))continue;
        seen.add(key);
        const chain=h.chains.auth_asym_id.value(ci),seq=h.residues.auth_seq_id.value(ri);
        const ins=h.residues.pdbx_PDB_ins_code.value(ri)||'';
        const label=code+' '+chain+' '+seq+ins;
        const copy=(labels.get(label)||0)+1;labels.set(label,copy);
        const atoms=[],ids=new Set();
        for(const i of indices){
          const name=h.atoms.label_atom_id.value(i);
          if(ids.has(name)||/^[HDT]$/.test(h.atoms.type_symbol.value(i)))continue;
          ids.add(name);atoms.push([xyz.x[i],xyz.y[i],xyz.z[i]]);
        }
        if(!atoms.length)continue;
        const placed=atoms.map(p=>apply(transform,p));
        const centre=axes.map(i=>placed.reduce((s,p)=>s+p[i],0)/placed.length);
        const selector={label_asym_id:h.chains.label_asym_id.value(ci),auth_seq_id:seq,label_comp_id:code};
        if(ins)selector.pdbx_PDB_ins_code=ins;
        const site={label:label+(copy>1?' · '+copy:''),code,selector,atoms,centre,t:transform,meshes:{},url,aligned:!!t,hasLipids:!!grid?.size,
          ...overlaps(placed,grid)};
        sites.push(site);
      }
    }
  } finally {await pl.build().delete(data.ref).commit();}
  sites.sort((a,b)=>Number(!!Object.keys(b.hits).length)-Number(!!Object.keys(a.hits).length)||Number(b.atoms.length>=6)-Number(a.atoms.length>=6));
  if(sites.length && !pl.isDisposed){
    if (m.modelBlob) URL.revokeObjectURL(m.modelBlob);
    m.modelBlob=URL.createObjectURL(new Blob([bytes],{type:'application/octet-stream'}));
    for(const site of sites)site.url=m.modelBlob;
  }
  m.mapSource=mapSource(id,String(method)).catch(()=>null);
  return sites;
}

// Convert PDBe density-server CIF storage axes and fractional coordinates to Cartesian Å.
// Use the full map statistics, never the local box standard deviation.
function contours(block,atoms,levels,overview=false,radius=3.2) {
  const split=block.split('_volume_data_3d.values');
  if(!split[1])throw Error('Missing density values');
  const info={};
  for(const line of split[0].split('\n'))if(line.startsWith('_volume_data_3d_info.')){
    const [name,value]=line.trim().split(/\s+/);info[name.split('.')[1]]=Number(value);
  }
  const triple=name=>axes.map(i=>info[name+'['+i+']']);
  const order=triple('axis_order'),size=triple('sample_count'),start=triple('origin'),dim=triple('dimensions');
  const [a,b,c]=triple('spacegroup_cell_size');
  const [al,be,ga]=triple('spacegroup_cell_angles').map(x=>x*Math.PI/180);
  const cy=(Math.cos(al)-Math.cos(be)*Math.cos(ga))/Math.sin(ga);
  const cz=Math.sqrt(1-Math.cos(be)**2-cy**2);
  const [nx,ny,nz]=size, count=nx*ny*nz;
  const vals=split[1].trim().split(/\s+/);
  if(!count||count>1000000||vals.length<count||!(info.sigma_source>0))throw Error('Invalid map box');
  const points=[],sigma=new Float32Array(count),stride=[1,nx,nx*ny];
  const around=new Map();
  const width=overview?4:radius+5;
  const bucket=p=>p.map(v=>Math.floor(v/width));
  for(const atom of atoms){
    const [x,y,z]=bucket(atom);
    for(let i=x-1;i<=x+1;i++)for(let j=y-1;j<=y+1;j++)for(let k=z-1;k<=z+1;k++){
      const key=[i,j,k].join(',');
      if(!around.has(key))around.set(key,[]);
      around.get(key).push(atom);
    }
  }
  const squares=[];
  const mean=overview?info.mean_sampled:info.mean_source;
  const stdev=overview?info.sigma_sampled:info.sigma_source;
  if(!(stdev>0))throw Error('Missing map statistics');
  for(let n=0;n<count;n++){
    const ix=[n%nx,Math.floor(n/nx)%ny,Math.floor(n/(nx*ny))],f=[];
    for(const i of axes)f[order[i]]=start[i]+dim[i]*ix[i]/size[i];
    const [x,y,z]=f;
    const p=[x*a+y*b*Math.cos(ga)+z*c*Math.cos(be),y*b*Math.sin(ga)+z*c*cy,z*c*cz];
    points.push(p);sigma[n]=(Number(vals[n])-mean)/stdev;
    const nearby=around.get(bucket(p).join(','));
    if(!nearby||!nearby.some(q=>(q[0]-p[0])**2+(q[1]-p[1])**2+(q[2]-p[2])**2<=width**2))continue;

    for(const [i,j] of [[0,1],[0,2],[1,2]])if(ix[i]+1<size[i]&&ix[j]+1<size[j])squares.push([n,n+stride[i],n+stride[i]+stride[j],n+stride[j]]);
  }
  const meshes={};
  for(const level of levels){
    const vertices=[],indices=[],cache=new Map();
    for(const face of squares){
      const cuts=[];
      for(let k=0;k<4;k++){
        const i=face[k],j=face[(k+1)%4];
        if((sigma[i]>=level)===(sigma[j]>=level))continue;
        const key=Math.min(i,j)*count+Math.max(i,j);
        if(!cache.has(key)){
          const u=(level-sigma[i])/(sigma[j]-sigma[i]);
          cache.set(key,vertices.length/3);
          for(const t of axes)vertices.push(points[i][t]+u*(points[j][t]-points[i][t]));
        }
        cuts.push(cache.get(key));
      }
      if(cuts.length===4&&(face.reduce((s,i)=>s+sigma[i],0)/4>=level)!==(sigma[face[0]]>=level))cuts.push(cuts.shift());
      indices.push(...cuts);
    }
    meshes[level]=overview?{vertices,indices}:clipLines(vertices,indices,around,bucket,radius);
  }
  return meshes;
}

// Intersect each contour segment with the union of the atom-centred spheres.
// Merge overlapping intervals so that overlapping atoms do not darken the mesh.
function clipLines(v,ix,grid,bucket,radius) {
  const vertices=[],indices=[];
  for(let k=0;k<ix.length;k+=2){
    const i=ix[k]*3,j=ix[k+1]*3;
    const p=[v[i],v[i+1],v[i+2]], delta=axes.map(a=>v[j+a]-p[a]);
    const len2=delta[0]**2+delta[1]**2+delta[2]**2;
    if(len2<1e-12)continue;
    const atoms=grid.get(bucket(p).join(','));
    if(!atoms)continue;
    const ranges=[];
    for(const q of atoms){
      const x=q[0]-p[0],y=q[1]-p[1],z=q[2]-p[2];
      const mid=(x*delta[0]+y*delta[1]+z*delta[2])/len2;
      const h2=mid*mid+(radius*radius-x*x-y*y-z*z)/len2;
      if(h2<=0)continue;
      const h=Math.sqrt(h2),lo=Math.max(0,mid-h),hi=Math.min(1,mid+h);
      if(lo>=hi)continue;
      if(lo===0&&hi===1){ranges.length=0;ranges.push([0,1]);break;}
      ranges.push([lo,hi]);
    }
    ranges.sort((a,b)=>a[0]-b[0]);
    for(let n=0;n<ranges.length;n++){
      let [lo,hi]=ranges[n];
      while(n+1<ranges.length&&ranges[n+1][0]<=hi)hi=Math.max(hi,ranges[++n][1]);
      const start=vertices.length/3;
      for(const t of [lo,hi])for(const a of axes)vertices.push(p[a]+t*delta[a]);
      indices.push(start,start+1);
    }
  }
  return {vertices,indices};
}
function pdbPositions(pdb) {
  return pdb.split('\n').filter(l=>/^(HETATM|ATOM  )/.test(l)&&!['H','D','T'].includes(l.slice(76,78).trim()))
    .map(l=>[30,38,46].map(i=>Number(l.slice(i,i+8))));
}
function cropAtoms(d,hit){
  if(!hit)return d.atoms||pdbPositions(d.pdb);
  const coords=Object.keys(d.hits).filter(k=>hit==='both'||k===hit)
    .flatMap(k=>d.lipidAtoms?d.lipidAtoms[k]:pdbPositions(d.hits[k]));
  // Invert the rigid assembly-to-membrane fit before querying the deposited map.
  return coords.map(p=>axes.map(i=>axes.reduce((sum,j)=>sum+(p[j]-d.t.translation[j])*d.t.rotation[3*i+j],0)));
}
export async function loadMap(m,d,signal,radius=3.2,hit=null){
  const source=await m.mapSource;
  if(!source)return 'No linked density map';
  const atoms=cropAtoms(d,hit);
  if(!atoms.length)return 'No atoms selected';
  const pad=10;
  const low=axes.map(i=>Math.floor(Math.min(...atoms.map(p=>p[i]))-pad));
  const high=axes.map(i=>Math.ceil(Math.max(...atoms.map(p=>p[i]))+pad));
  if(high.some((v,i)=>v-low[i]>105))return 'Site too large for a local map';
  const url='https://www.ebi.ac.uk/pdbe/densities/'+source+'/box/'+low.join(',')+'/'+high.join(',')+'?detail=1&encoding=cif';
  if(d.box?.url!==url){
    const res=await fetch(url,{signal});
    if(!res.ok)throw Error('Density unavailable');
    const blocks=(await res.text()).split(/^data_/m).filter(b=>b.includes('_volume_data_3d.values'));
    signal.throwIfAborted();
    if(!blocks.length)throw Error('Empty density');
    d.box={url,blocks};
  }
  signal.throwIfAborted();
  const blocks=d.box.blocks;
  const em=source.startsWith('em/');
  d.mapName=em?source.slice(3).toUpperCase():'X-ray';
  const meshes=contours(blocks[0],atoms,em?[1,2,3,4,5]:[.8,1,1.5,2],false,radius);
  if(!em&&blocks[1])Object.assign(meshes,contours(blocks[1],atoms,[3,-3],false,radius));
  d.meshes=meshes;
  return '';
}

// Overview maps use PDBe's low-detail grid. Sample coordinates in the deposited
// frame, then apply the same assembly operators and membrane fit as the model.
export async function overview(m,id,method,signal,requestedLevel) {
  const source=await mapSource(id,method);
  if(!source)throw Error('No linked density map');
  signal.throwIfAborted();
  const lib=window.molstar.lib.structure;
  const structs=m.viewer.plugin.managers.structure.hierarchy.current.structures;
  const model=structs.map(s=>s.cell.obj?.data?.model).find(x=>x?.entryId.toLowerCase().endsWith(id)&&x.sourceData.kind==='mmCIF');
  if(!model)throw Error('Experimental model not ready');
  const base=lib.Structure.ofModel(model);
  const meta=m.expData;
  const assembly=meta.assembly_id?await lib.StructureSymmetry.buildAssembly(base,String(meta.assembly_id)).run():base;
  const groups=new Map(),xyz=model.atomicConformation;
  for(const unit of assembly.units){
    if(unit.kind!==0)continue;
    const matrix=unit.conformation.operator.matrix;
    // Operators that copy exactly the same atoms can reuse a single map crop.
    const key=matrix.join(',');
    if(!groups.has(key))groups.set(key,{t:compose(meta.transform,matrix),ids:[]});
    const ids=groups.get(key).ids;
    for(const i of unit.elements){
      if(model.atomicHierarchy.derived.residue.moleculeType[model.atomicHierarchy.residueAtomSegments.index[i]]===2)continue;
      ids.push(i);
    }
  }
  const crops=new Map();
  for(const g of groups.values()){
    if(!g.ids.length)continue;
    const key=g.ids.join(',');
    if(!crops.has(key))crops.set(key,{atoms:g.ids.map(i=>[xyz.x[i],xyz.y[i],xyz.z[i]]),transforms:[]});
    crops.get(key).transforms.push(g.t);
  }
  if(crops.size>8||groups.size>64)throw Error('Assembly too large for overview');
  const em=source.startsWith('em/'),level=requestedLevel||(em?3:1.5);
  const layers=[];
  let segments=0;
  for(const {atoms,transforms} of crops.values()){
    if(atoms.length>200000)throw Error("Map too large for overview");
    const low=[Infinity,Infinity,Infinity],high=[-Infinity,-Infinity,-Infinity];
    for(const p of atoms)for(const k of axes){
      low[k]=Math.min(low[k],Math.floor(p[k]-6));high[k]=Math.max(high[k],Math.ceil(p[k]+6));
    }
    if(high.some((x,i)=>x-low[i]>550))throw Error('Map too large for overview');
    const res=await fetch('https://www.ebi.ac.uk/pdbe/densities/'+source+'/box/'+low.join(',')+'/'+high.join(',')+'?detail=0&encoding=cif',{signal});
    if(!res.ok)throw Error('PDBe map unavailable');
    const block=(await res.text()).split(/^data_/m).find(b=>b.includes('_volume_data_3d.values'));
    if(!block)throw Error('No density returned');
    const meshes=contours(block,atoms,[level],true);
    segments+=transforms.length*meshes[level].indices.length/2;
    if(segments>220000)throw Error('Map too large for overview');
    for(const t of transforms)layers.push({t,meshes,em});
  }
  if(!segments)throw Error('No overview contour');
  return {layers,level:String(level),name:em?source.slice(3).toUpperCase():'X-ray'};
}

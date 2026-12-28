import {backbone,assign} from './dssp.mjs';
import fs from 'fs';
const B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/';
const L=fs.readFileSync('zz/cys.txt','utf8').trim().split('\n').map(x=>x.split(' '));
const med=a=>a.sort((x,y)=>x-y)[a.length>>1];
async function one([k,f,p]){
  const r=await fetch(B+k+(p==='1'?'/ccd2md/dppc/web.pdb':'/memprotmd/dppc/structures/web_vis.pdb')); if(!r.ok) return [k,'ERR'+r.status];
  const t=await r.text(), z=[];
  for(const l of t.split('\n')) if(/^(ATOM|HETATM)/.test(l)&&/^DPP/.test(l.slice(17,21))&&/^P\d*$/.test(l.slice(12,16).trim())) z.push(+l.slice(46,54));
  if(z.length<20) return [k,'nolipid'];
  let m=(Math.min(...z)+Math.max(...z))/2; m=z.length?((a=>{const M=med([...a]);const u=a.filter(v=>v>M),d=a.filter(v=>v<=M);return (med(u)+med(d))/2})(z)):m;
  const res=backbone(t),ss=assign(res); let up=0,dn=0;
  res.forEach((r,i)=>{const d=r.CA[2]-m; if(ss[i]==='E'){ if(d>22)up++; else if(d<-22)dn++; }});
  const s=f==='1'?-1:1; return [k,s*(up-dn)/Math.max(1,up+dn),up+dn,f];
}
const out=[]; let i=0;
await Promise.all(Array.from({length:4},async()=>{while(i<L.length){const x=L[i++];try{out.push(await one(x))}catch(e){out.push([x[0],'ERR '+e.message])}}}));
const up=out.filter(x=>x[1]>.6),dn=out.filter(x=>x[1]<-.6),o=out.filter(x=>!(x[1]>.6)&&!(x[1]<-.6));
console.log('RR up',up.length,'down',dn.length,'other',o.length);
console.log('RR down',JSON.stringify(dn)); console.log('RR other',JSON.stringify(o));
console.log('RR alka',JSON.stringify(out.filter(x=>/21rx|22pn|22pp|22qf|22qj/.test(x[0]))));

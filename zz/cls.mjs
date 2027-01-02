import fs from 'fs';
const src = fs.readFileSync('zz/app.js','utf8');
const a = src.indexOf('  function lipidClasses(');
const b = src.indexOf('  function classesOf(');
const helpers = `
var AA = ' ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL ';
var LIP_CUT = [0.20, 0.65];
function lipidNames(name, list) {
  var n = String(name).toUpperCase(), s3 = n.slice(0,3), out=[n];
  var clash = (list||[]).some(function(o){o=String(o).toUpperCase(); return o!==n && o.slice(0,3)===s3;});
  if (!clash && s3!==n) out.push(s3);
  return out;
}`;
const fn = new Function(helpers + src.slice(a,b) + '\nreturn lipidClasses;')();
const t = fs.readFileSync(process.argv[2],'utf8');
const r = fn(t, JSON.parse(process.argv[3]));
console.log(r ? JSON.stringify(r.n) : 'null');

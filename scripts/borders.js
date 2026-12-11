const tj=require('topojson-client');const fs=require('fs');
const t=JSON.parse(fs.readFileSync('node_modules/world-atlas/countries-10m.json'));
const fc=tj.feature(t,t.objects.countries);
const keep=['Guyana','Suriname','France','Brazil','Venezuela'];
const box=[-60.5,1.5,-50,9];
const inb=([x,y])=>x>=box[0]-2&&x<=box[2]+2&&y>=box[1]-2&&y<=box[3]+2;
const r=a=>a.map(([x,y])=>[+x.toFixed(4),+y.toFixed(4)]);
const out={type:'FeatureCollection',features:[]};
for(const f of fc.features){ if(!keep.includes(f.properties.name))continue;
  const polys=f.geometry.type==='Polygon'?[f.geometry.coordinates]:f.geometry.coordinates;
  const sel=polys.filter(p=>p[0].some(inb)).map(p=>p.map(r));
  if(sel.length) out.features.push({type:'Feature',properties:{name:f.properties.name==='France'?'French Guiana':f.properties.name},geometry:{type:'MultiPolygon',coordinates:sel}});
}
fs.writeFileSync('countries.json',JSON.stringify(out));
console.log(out.features.map(f=>f.properties.name), fs.statSync('countries.json').size);

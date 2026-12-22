// Blind period recovery on real TESS SPOC light curves; frozen sector holdout.
// Run: node scripts/tess_holdout.cjs /path/to/sector44.fits /path/to/sector45.fits > tess_holdout.json
// Data: https://github.com/Biswajit1999/gj3470b-exoplanet-report/tree/master/data
// MAST collection DOI: 10.17909/t9-nmc8-f686. TIC 19028197, S44 and S45.
// Source Git blobs: 04d5276069762b5976d26a27794b1af6c1dcc0f9, fcf550ad95067b85fdf8ef2f9b40800b03e07b86.
// Search 2026-12-22: Kovacs et al. 2002 BLS (10.1051/0004-6361:20020802);
// NASA TESS SAP/PDCSAP docs https://heasarc.gsfc.nasa.gov/docs/tess/LightCurveFile-Object-Tutorial.html
// Beatty et al. 2024 (10.3847/2041-8213/ad55e9) already refine the period.
// Reproducible known-planet benchmark, not a discovery or new algorithm.
// Conditional 2–5 d search, 0.002 d grid, four durations, quality==0 and positive
// finite SAP/PDC flux/errors; global median normalization; no local detrending.
// Train only on S44. Freeze period, phase, width for S45; refit depth only.
// SAP/PDC are alternative reductions of the same data, not independent evidence.
// Formal errors assume independent cadences; event SEM is descriptive with few events.
// No search-wide FAP or period CI; 0.002 d grid is resolution, not uncertainty.
// Implementation with coding assistance; validation checks and real-data run completed.
// Expected archive SHA256 values from data/SOURCE.md; CLI verifies before analysis.
function readFits(b,sector){
 function hdr(off){const h={};for(let k=off;k+80<=b.length;k+=80){const v=String.fromCharCode(...b.subarray(k,k+80)),key=v.slice(0,8).trim();if(key==="END")return {h,next:Math.ceil((k+80)/2880)*2880};if(v[8]==="=")h[key]=v.slice(10).split(" /")[0].trim().replace(/^'|'\s*$/g,"").trim()}throw Error("Missing FITS END")}
 const p=hdr(0),a=hdr(p.next),h=a.h;if(p.h.NAXIS!=="0"||p.h.TICID!=="19028197"||+p.h.SECTOR!==sector||h.EXTNAME!=="LIGHTCURVE"||h.TIMESYS!=="TDB"||h.BJDREFI!=="2457000"||+h.BJDREFF!==0||h.SIMDATA!=="F")throw Error("Unexpected FITS metadata");
 const cols={},sizes={D:8,E:4,J:4};let offset=0;
 for(let i=1;i<=+h.TFIELDS;i++){const fmt=h["TFORM"+i],name=h["TTYPE"+i];if(!sizes[fmt])throw Error("Unsupported field "+fmt);cols[name]={offset,fmt};offset+=sizes[fmt]}
 if(offset!==+h.NAXIS1||a.next+offset*(+h.NAXIS2)>b.length)throw Error("Invalid table size");
 const d=new DataView(b.buffer,b.byteOffset,b.byteLength);function get(i,name){const c=cols[name];if(!c)throw Error("Missing column "+name);const at=a.next+i*offset+c.offset;return c.fmt==="D"?d.getFloat64(at,false):c.fmt==="E"?d.getFloat32(at,false):d.getInt32(at,false)}
 const rows=[];for(let i=0;i<+h.NAXIS2;i++){if(get(i,"QUALITY")!==0)continue;const v=["TIME","SAP_FLUX","SAP_FLUX_ERR","PDCSAP_FLUX","PDCSAP_FLUX_ERR"].map(k=>get(i,k));if(v.every(Number.isFinite)&&v[2]>0&&v[4]>0&&v[1]>0&&v[3]>0)rows.push(v)}
 if(rows.length<100||rows.some((r,i)=>i>0&&r[0]<=rows[i-1][0]))throw Error("Invalid cadence sequence");
 return {sector,raw:+h.NAXIS2,rows};
}

function median(a){const x=[...a].sort((a,b)=>a-b),m=x.length>>1;return x.length%2?x[m]:(x[m-1]+x[m])/2}

function prep(d,kind,weighted){const k=kind==="SAP"?1:3,med=median(d.rows.map(r=>r[k]));return d.rows.map(r=>[r[0]-2500,1e6*(r[k]/med-1),weighted?1/(1e6*r[k+1]/med)**2:1])}

function phaseBin(t,p,n){const q=t/p;return Math.min(n-1,Math.floor((q-Math.floor(q))*n))}

function search(rows,n=256,lo=2,hi=5,step=.002){
 let best={score:-Infinity};const spectrum=[];
 for(let k=0;k<=Math.round((hi-lo)/step);k++){
 const p=lo+k*step,ws=new Float64Array(n),ys=new Float64Array(n),cs=new Uint32Array(n);let W=0,Y=0;
 for(const [t,y,w] of rows){const b=phaseBin(t,p,n);ws[b]+=w;ys[b]+=w*y;cs[b]++;W+=w;Y+=w*y}
 let local=-Infinity;
 for(const hr of [1,1.5,2,2.5]){
 const width=Math.max(1,Math.round(hr/24/p*n));let w=0,y=0,c=0;
 for(let j=0;j<width;j++){w+=ws[j];y+=ys[j];c+=cs[j]}
 for(let s=0;s<n;s++){
 if(c>=20&&rows.length-c>=20&&w>0&&W-w>0){const depth=(Y-y)/(W-w)-y/w,score=depth>0?depth**2/(1/w+1/(W-w)):0;if(score>local)local=score;if(score>best.score)best={period:p,start:s,width,bins:n,durationHours:width/n*p*24,score,depth};}
 const j=(s+width)%n;w+=ws[j]-ws[s];y+=ys[j]-ys[s];c+=cs[j];
 }}
 spectrum.push([p,local]);
 }
 return {best,spectrum};
}

function inside(t,m){return (phaseBin(t,m.period,m.bins)-m.start+m.bins)%m.bins<m.width}

function frozen(rows,m){
 let w=0,y=0,W=0,Y=0,n=0;for(const [t,f,a] of rows){W+=a;Y+=a*f;if(inside(t,m)){w+=a;y+=a*f;n++}}
 if(n<20||rows.length-n<20)throw Error("Insufficient in/out cadences");const depth=(Y-y)/(W-w)-y/w;
 return {nIn:n,nOut:rows.length-n,depth,formalSigma:Math.sqrt(1/w+1/(W-w))};
}

function eventDepths(rows,m){
 const mid=(m.start+m.width/2)/m.bins*m.period,groups=new Map();
 for(const [t,y,w] of rows){const e=Math.round((t-mid)/m.period),dt=t-mid-e*m.period;if(Math.abs(dt)>.25)continue;const g=groups.get(e)||[0,0,0,0,0,0];if(inside(t,m)){g[0]+=y*w;g[1]+=w;g[4]++}else{g[2]+=y*w;g[3]+=w;g[5]++}groups.set(e,g)}
 const events=[...groups].filter(([e,g])=>g[4]>=20&&g[5]>=50).map(([e,g])=>({epoch:e,depth:g[2]/g[3]-g[0]/g[1],nIn:g[4],nOut:g[5]}));
 const mean=events.length?events.reduce((s,e)=>s+e.depth,0)/events.length:null,sem=events.length>1?Math.sqrt(events.reduce((s,e)=>s+(e.depth-mean)**2,0)/(events.length*(events.length-1))):null;
 return {events,mean,sem};
}

function fold(rows,m,bins=80){const out=Array.from({length:bins},()=>[0,0,0]);const mid=(m.start+m.width/2)/m.bins;for(const [t,y,w] of rows){const q=t/m.period-mid,ph=q-Math.floor(q+.5),k=Math.min(bins-1,Math.floor((ph+.5)*bins));out[k][0]+=w*y;out[k][1]+=w;out[k][2]++}return out.map((a,i)=>({phase:(i+.5)/bins-.5,fluxPpm:a[1]?a[0]/a[1]:null,n:a[2]}))}

function checks(){
 const wrap={period:3,start:14,width:4,bins:16};if(!inside(2.9,wrap)||!inside(.1,wrap)||inside(1.5,wrap))throw Error("phase wrap");
 const m={period:3,start:34,width:4,bins:128};const rows=Array.from({length:6000},(_,i)=>{const t=i*.005;return [t,inside(t,m)?-1000:0,1]});const f=frozen(rows,m);if(Math.abs(f.depth-1000)>1e-9)throw Error("frozen amplitude");
 const a=search(rows,128,2.9,3.1,.01).best;if(Math.abs(a.period-3)>.03)throw Error("injected period: "+a.period);
 if(phaseBin(-.1,1,10)!==9)throw Error("negative time");
 return 4;
}

function run(a,b){
 const base=prep(a,"PDC",true),test=prep(b,"PDC",true),q=search(base),m=q.best;
 const variants=[["PDCSAP weighted",m],["PDCSAP unweighted",search(prep(a,"PDC",false)).best],["SAP weighted",search(prep(a,"SAP",true)).best],["PDCSAP 128 bins",search(base,128).best]];
 const sensitivity=variants.map(([label,v])=>({label,period:v.period,durationHours:v.durationHours,trainDepth:v.depth,test:frozen(test,v),testEvents:eventDepths(test,v)}));
 if(Math.abs(m.period-3.33665)>.04)throw Error("Known-target recovery regression");
 return {target:"TIC 19028197 / GJ 3470 b",training:{sector:a.sector,raw:a.raw,selected:a.rows.length},holdout:{sector:b.sector,raw:b.raw,selected:b.rows.length},model:m,trainingFit:frozen(base,m),holdoutFit:frozen(test,m),trainingEvents:eventDepths(base,m),holdoutEvents:eventDepths(test,m),sensitivity,periodogram:q.spectrum,foldTrain:fold(base,m),foldHoldout:fold(test,m),checks:checks()};
}

if(require.main===module){
 const fs=require("node:fs"),crypto=require("node:crypto");
 const paths=process.argv.slice(2); if(paths.length!==2)throw Error("Provide sector 44 and 45 FITS paths");
 const expected=["b4dd4452c64df8e68bc5254cc079fb667dc73daee4a1d31c180b38a519ac716a","14cab27749f150defe200e6c74292dd13e1b797ad2cea03832ee11b70ecf1642"];
 const bytes=paths.map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash("sha256").update(b).digest("hex")!==expected[i])throw Error("SHA256 mismatch: "+p);return b});
 console.log(JSON.stringify(run(readFits(bytes[0],44),readFits(bytes[1],45)),null,2));
}
module.exports={readFits,prep,search,frozen,eventDepths,checks,run};

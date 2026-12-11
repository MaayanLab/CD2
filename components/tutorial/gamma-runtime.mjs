// Adapted from the user-supplied gamma explorer. Each mounted instance owns its controls and lifecycle.
export const explorerMarkup="<div class=\"band\">\n<h3>Characteristic direction: how gamma bends the arrow</h3>\n<p class=\"lede\">Each sample is a point in gene-expression space. The characteristic direction <b>b</b> is the unit normal to the plane that separates the two groups. Gamma sets how much of the sample covariance the method trusts: at 0, b is the plain difference in group means; at 1, it is full LDA.</p>\n<div class=\"grid\">\n  <div>\n    <div class=\"fig\" data-explorer-id=\"fig\" id=\"INSTANCE-fig\" tabindex=\"0\" role=\"img\" aria-label=\"3D view of samples, separating plane and characteristic direction\"><svg data-explorer-id=\"svg\" id=\"INSTANCE-svg\"></svg></div>\n    <div class=\"legend\">\n      <span><i class=\"dot\" style=\"background:var(--ctrl)\"></i>Control (class 1)</span>\n      <span><i class=\"dot\" style=\"background:var(--trt)\"></i>Treatment (class 2)</span>\n      <span><i class=\"dot\" style=\"background:var(--plane);border-radius:2px\"></i>Separating plane</span>\n      <span>Dashed: b at \u03b3 = 0 and \u03b3 = 1</span>\n    </div>\n    <div class=\"hint\">Drag to rotate, or focus the figure and use the arrow keys.</div>\n  </div>\n  <div class=\"panel\">\n   <div class=\"col\">\n    <label for=\"INSTANCE-g\">Shrinkage parameter \u03b3</label>\n    <div class=\"big\" data-explorer-id=\"gv\" id=\"INSTANCE-gv\">1.00</div>\n    <input type=\"range\" data-explorer-id=\"g\" id=\"INSTANCE-g\" min=\"0\" max=\"1\" step=\"0.01\" value=\"1\">\n    <div class=\"row\" data-explorer-id=\"presets\" id=\"INSTANCE-presets\">\n      <button data-g=\"0\">\u03b3 = 0, mean difference</button>\n      <button data-g=\"0.5\">0.5</button>\n      <button data-g=\"1\">\u03b3 = 1, LDA</button>\n    </div>\n    <h2>Components of b (unit length)</h2>\n    <div class=\"bars\" data-explorer-id=\"bars\" id=\"INSTANCE-bars\"></div>\n    <h2>How far b has turned</h2>\n    <div class=\"stats\" data-explorer-id=\"stats\" id=\"INSTANCE-stats\"></div>\n    <h2>What the R code computes</h2>\n    <div class=\"eq\">b \u221d V (\u03b3 D + \u03c3(1 \u2212 \u03b3) I)<sup>\u22121</sup> V<sup>T</sup> (\u03bc<sub>2</sub> \u2212 \u03bc<sub>1</sub>)</div>\n    <p style=\"font-size:13px;color:var(--mute);margin:8px 0 0\">V: kept principal axes. D: scatter of PC scores pooled over both classes, divided by n\u2081 + n\u2082 \u2212 2. \u03c3: mean of diag(D).</p>\n   </div>\n   <div class=\"col\">\n    <h2 style=\"margin-top:0\">Synthetic data</h2>\n    <label for=\"INSTANCE-r\" style=\"font-weight:400\">Correlation between genes 1, 2 and 3 (\u03c1): <b data-explorer-id=\"rv\" id=\"INSTANCE-rv\">0.70</b></label>\n    <input type=\"range\" data-explorer-id=\"r\" id=\"INSTANCE-r\" min=\"-0.45\" max=\"0.95\" step=\"0.05\" value=\"0.7\">\n    <p style=\"font-size:13px;color:var(--mute);margin:0 0 10px\">Shared by every gene pair within each group. With equal variances, \u03c1 = 0 gives round clouds where \u03b3 barely matters; higher \u03c1 stretches them along (1, 1, 1) and turns LDA away from the mean difference.</p>\n    <div class=\"vars\" data-explorer-id=\"vars\" id=\"INSTANCE-vars\"><span></span><span class=\"vh\"><i class=\"dot\" style=\"background:var(--ctrl)\"></i>Control</span><span class=\"vh\"><i class=\"dot\" style=\"background:var(--trt)\"></i>Treatment</span></div>\n    <p style=\"font-size:13px;color:var(--mute);margin:2px 0 6px\">Variance of each gene across the samples of each group.</p>\n    <div class=\"row\" style=\"margin-bottom:12px\"><button data-explorer-id=\"eqvar\" id=\"INSTANCE-eqvar\">Equal variances</button></div>\n    <label for=\"INSTANCE-n\" style=\"font-weight:400\">Samples per group: <b data-explorer-id=\"nv\" id=\"INSTANCE-nv\">14</b></label>\n    <input type=\"range\" data-explorer-id=\"n\" id=\"INSTANCE-n\" min=\"3\" max=\"40\" step=\"1\" value=\"14\">\n    <div class=\"row\"><button data-explorer-id=\"resample\" id=\"INSTANCE-resample\">Resample data</button><button data-explorer-id=\"reset\" id=\"INSTANCE-reset\">Reset view</button></div>\n   </div>\n  </div>\n</div>\n<p class=\"note\">Synthetic data: three genes, two Gaussian groups with shifted means, pairwise correlation \u03c1 between all three genes, and a variance per gene set separately for each group (default 0.64 everywhere). b is recomputed live following <code>chdirSig</code> in ChDir-06.R (prcomp, keep PCs with variance fraction above 0.001, D from globally centred PC scores, then normalise). The plane passes through the midpoint of the two group means. Schematic for the CD tutorial and white paper; not real data. This educational R-style calculation illustrates covariance shrinkage; the web analysis engine also standardizes expression values before PCA, as documented in About.</p>\n</div>";
export function mountExplorer(root,prefix){

const $=id=>root.querySelector(`[data-explorer-id="${id}"]`);
const controller=new AbortController();
const listen=(element,event,handler)=>element.addEventListener(event,handler,{signal:controller.signal});
const svg=$('svg'),fig=$('fig');
let gamma=1,nPer=14,seed=7,rho=0.7,VAR0=0.64,vars=[[0.64,0.64,0.64],[0.64,0.64,0.64]],az=-0.66,el=0.38;
// start near the view along b(0) x b(1), where both ghost arrows lie flat on screen, tilted about 37° toward b(1) so the plane shows
function autoView(){const P=D;let v=cross(chdir(P,0),chdir(P,1));if(norm(v)<1e-6)return;v=unit(add(mul(unit(v),Math.cos(0.65)),mul(chdir(P,1),Math.sin(0.65))));
  let a=Math.atan2(v[0],v[1]),yp=Math.hypot(v[0],v[1]),e=Math.atan2(-v[2],yp);if(e<0){a=Math.atan2(-v[0],-v[1]);e=-e}
  az=a;el=Math.min(e,0.9)}
let D=null;

// ---------- small linear algebra ----------
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]];
const mul=(a,s)=>[a[0]*s,a[1]*s,a[2]*s];
const norm=a=>Math.hypot(a[0],a[1],a[2]);
const unit=a=>mul(a,1/norm(a));
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function jacobi(S){ // symmetric eigen-decomposition; returns {vals, vecs (columns)}
  const A=S.map(r=>r.slice()),n=A.length,V=A.map((r,i)=>r.map((_,j)=>i===j?1:0));
  for(let sweep=0;sweep<60;sweep++){
    let off=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)off+=A[i][j]**2;
    if(off<1e-20)break;
    for(let p=0;p<n;p++)for(let q=p+1;q<n;q++){
      if(Math.abs(A[p][q])<1e-15)continue;
      const th=(A[q][q]-A[p][p])/(2*A[p][q]),t=Math.sign(th||1)/(Math.abs(th)+Math.sqrt(th*th+1)),c=1/Math.sqrt(t*t+1),s=t*c;
      for(let k=0;k<n;k++){const akp=A[k][p],akq=A[k][q];A[k][p]=c*akp-s*akq;A[k][q]=s*akp+c*akq}
      for(let k=0;k<n;k++){const apk=A[p][k],aqk=A[q][k];A[p][k]=c*apk-s*aqk;A[q][k]=s*apk+c*aqk}
      for(let k=0;k<n;k++){const vkp=V[k][p],vkq=V[k][q];V[k][p]=c*vkp-s*vkq;V[k][q]=s*vkp+c*vkq}
    }
  }
  const idx=[...Array(n).keys()].sort((a,b)=>A[b][b]-A[a][a]);
  return {vals:idx.map(i=>A[i][i]),vecs:idx.map(i=>V.map(r=>r[i]))};
}
function solve(M,y){ // Gaussian elimination with partial pivoting
  const k=M.length,A=M.map((r,i)=>[...r,y[i]]);
  for(let c=0;c<k;c++){
    let p=c;for(let r=c+1;r<k;r++)if(Math.abs(A[r][c])>Math.abs(A[p][c]))p=r;
    [A[c],A[p]]=[A[p],A[c]];
    for(let r=0;r<k;r++)if(r!==c){const f=A[r][c]/A[c][c];for(let j=c;j<=k;j++)A[r][j]-=f*A[c][j]}
  }
  return A.map((r,i)=>r[k]/r[i]);
}

// ---------- synthetic data ----------
function rng(s){return()=>{s|=0;s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}
// Within-class covariance: unit variances, every pair of genes correlated at rho (equicorrelation).
// The same standard-normal draws are reused, so moving rho reshapes the clouds smoothly instead of re-rolling them.
let Z=null,zSeed=null;
function makeData(){
  if(zSeed!==seed){const r=rng(seed),gauss=()=>{let u=0;while(!u)u=r();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*r())};
    Z=[0,1].map(()=>[...Array(40)].map(()=>[gauss(),gauss(),gauss()]));zSeed=seed}
  const C=[[1,rho,rho],[rho,1,rho],[rho,rho,1]],L=[[0,0,0],[0,0,0],[0,0,0]];   // Cholesky of C
  for(let i=0;i<3;i++)for(let j=0;j<=i;j++){let t=C[i][j];for(let k=0;k<j;k++)t-=L[i][k]*L[j][k];L[i][j]=i===j?Math.sqrt(t):t/L[j][j]}
  const d=[1.0,1.0,0.4];   // treatment minus control mean
  // group g: x_i = mu_i + sqrt(var[g][i]) * (L z)_i, so Cov = diag(sd) C diag(sd)
  const draw=(z,mu,v)=>[0,1,2].map(i=>mu[i]+Math.sqrt(v[i])*(L[i][0]*z[0]+L[i][1]*z[1]+L[i][2]*z[2]));
  return {X1:Z[0].slice(0,nPer).map(z=>draw(z,[0,0,0],vars[0])),X2:Z[1].slice(0,nPer).map(z=>draw(z,d,vars[1]))};
}

// ---------- chdirSig (R), for 3 genes ----------
function prep({X1,X2}){
  const X=[...X1,...X2],N=X.length,mean=a=>mul(a.reduce(add,[0,0,0]),1/a.length);
  const mu=mean(X),Xc=X.map(x=>sub(x,mu));
  const C=[0,1,2].map(i=>[0,1,2].map(j=>Xc.reduce((s,x)=>s+x[i]*x[j],0)/(N-1)));
  const {vals,vecs}=jacobi(C),tot=vals.reduce((a,b)=>a+Math.max(b,0),0);
  const keep=vals.filter(v=>v/tot>0.001).length,V=vecs.slice(0,keep);      // V: list of kept PC axes
  const Rsc=Xc.map(x=>V.map(v=>dot(x,v)));                                   // PC scores (globally centred)
  const n1=X1.length,n2=X2.length;
  const Dd=V.map((_,i)=>V.map((_,j)=>Rsc.reduce((s,r)=>s+r[i]*r[j],0)/(n1+n2-2)));
  const sigma=Dd.reduce((s,r,i)=>s+r[i],0)/keep;
  const m1=mean(X1),m2=mean(X2),meanvec=sub(m2,m1);
  return {V,Dd,sigma,keep,meanvec,m1,m2,mu,X1,X2};
}
function chdir(P,g){
  const {V,Dd,sigma,keep,meanvec}=P;
  const M=Dd.map((r,i)=>r.map((v,j)=>g*v+(i===j?sigma*(1-g):0)));
  const z=solve(M,V.map(v=>dot(v,meanvec)));
  return unit(V.reduce((acc,v,i)=>add(acc,mul(v,z[i])),[0,0,0]));
}

// ---------- view ----------
function rotate(p){ // world (x=gene1,y=gene2,z=gene3 up) -> [screenX, depth, screenUp]
  const ca=Math.cos(az),sa=Math.sin(az),ce=Math.cos(el),se=Math.sin(el);
  const x=ca*p[0]-sa*p[1],y=sa*p[0]+ca*p[1],z=p[2];
  return [x,ce*y-se*z,se*y+ce*z];
}
const V8=[];for(const i of[-1,1])for(const j of[-1,1])for(const k of[-1,1])V8.push([i,j,k]);
const E12=[];for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)if(Math.abs(V8[a][0]-V8[b][0])+Math.abs(V8[a][1]-V8[b][1])+Math.abs(V8[a][2]-V8[b][2])===2)E12.push([a,b]);
const f=v=>v.toFixed(1);

function draw(){
  const W=fig.clientWidth,H=fig.clientHeight;if(!W||!D)return;
  const S=Math.min(W,H)*0.3,OX=W/2,OY=H*0.52;
  const P=p=>{const q=rotate(p);return [OX+S*q[0],OY-S*q[2]]},dep=p=>rotate(p)[1];
  const all=[...D.X1,...D.X2];
  const h=Math.max(...all.flatMap(x=>sub(x,D.mu).map(Math.abs)))*1.08;
  const toC=x=>mul(sub(x,D.mu),1/h);                              // isotropic scaling keeps angles true
  const b=chdir(D,gamma),b0=chdir(D,0),b1=chdir(D,1);
  const mid=toC(mul(add(D.m1,D.m2),0.5));
  // plane ∩ cube
  let poly=[];
  for(const[a,c]of E12){const da=dot(sub(V8[a],mid),b),dc=dot(sub(V8[c],mid),b);
    if(da*dc<0){const t=da/(da-dc);poly.push(add(V8[a],mul(sub(V8[c],V8[a]),t)))}}
  const u=unit(Math.abs(b[2])<0.9?cross(b,[0,0,1]):cross(b,[1,0,0])),w=cross(b,u);
  poly.sort((p,q)=>Math.atan2(dot(sub(p,mid),w),dot(sub(p,mid),u))-Math.atan2(dot(sub(q,mid),w),dot(sub(q,mid),u)));
  const far=V8.reduce((bi,v,i)=>dep(v)>dep(V8[bi])?i:bi,0);
  const line=(p,q,cls)=>{const[a,c]=[P(p),P(q)];return`<line x1="${f(a[0])}" y1="${f(a[1])}" x2="${f(c[0])}" y2="${f(c[1])}" class="${cls}"/>`};
  let o='';
  o+=E12.filter(e=>e.includes(far)).map(([a,c])=>line(V8[a],V8[c],'edge back')).join('');
  if(poly.length>2)o+=`<polygon class="plane" points="${poly.map(p=>P(p).map(f).join(',')).join(' ')}"/>`;
  const pts=[...D.X1.map(x=>[toC(x),'c1']),...D.X2.map(x=>[toC(x),'c2'])].sort((p,q)=>dep(q[0])-dep(p[0]));
  const r0=Math.max(4.5,S/34);
  o+=pts.map(([p,c])=>{const[x,y]=P(p);return`<circle class="pt ${c}" cx="${f(x)}" cy="${f(y)}" r="${f(r0*(1-0.18*dep(p)))}"/>`}).join('');
  o+=E12.filter(e=>!e.includes(far)).map(([a,c])=>line(V8[a],V8[c],'edge')).join('');
  const L=0.75,[x0,y0]=P(mid);
  for(const[v,t]of[[b0,'γ = 0'],[b1,'γ = 1']]){const tip=add(mid,mul(v,L));const[x,y]=P(tip);
    o+=line(mid,tip,'ghost');o+=`<text class="glbl" x="${f(x+(x>=x0?8:-8))}" y="${f(y-6)}" text-anchor="${x>=x0?'start':'end'}">${t}</text>`}
  const tip=add(mid,mul(b,L)),[x1,y1]=P(tip);
  o+=`<line class="bh" x1="${f(x0)}" y1="${f(y0)}" x2="${f(x1)}" y2="${f(y1)}"/><line class="b" x1="${f(x0)}" y1="${f(y0)}" x2="${f(x1)}" y2="${f(y1)}" marker-end="url(#${prefix}-hd)"/>`;
  o+=`<circle cx="${f(x0)}" cy="${f(y0)}" r="4.5" style="fill:var(--ink);stroke:var(--halo);stroke-width:1.5"/>`;
  o+=`<text class="lbl" x="${f(x1+(x1>=x0?12:-12))}" y="${f(y1+(y1<y0?-6:18))}" text-anchor="${x1>=x0?'start':'end'}">b</text>`;
  // axis triad
  const tx=W<520?52:72,ty=H-40,AL=W<520?24:30;
  const labs=[[1,0,0],[0,1,0],[0,0,1]].map((ax,i)=>{const q=rotate(ax),dx=AL*q[0],dy=-AL*q[2],len=Math.hypot(dx,dy);
    o+=`<line class="ax" x1="${tx}" y1="${ty}" x2="${f(tx+dx)}" y2="${f(ty+dy)}" marker-end="url(#${prefix}-ah)"/>`;
    return {t:W<520?'g'+(i+1):'Gene '+(i+1),x:len>10?tx+dx+dx/len*20:tx+24,y:len>10?ty+dy+dy/len*12+4:ty+4}});
  labs.sort((p,q)=>p.y-q.y);for(let i=1;i<3;i++)if(labs[i].y-labs[i-1].y<15&&Math.abs(labs[i].x-labs[i-1].x)<60)labs[i].y=labs[i-1].y+15;
  o+=labs.map(l=>`<text class="axl" text-anchor="middle" x="${f(l.x)}" y="${f(l.y)}">${l.t}</text>`).join('');
  svg.innerHTML=`<defs><marker id="${prefix}-hd" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="4.5" markerHeight="4.5" orient="auto"><path d="M0,0L10,5L0,10z" style="fill:var(--ink)"/></marker><marker id="${prefix}-ah" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0L10,5L0,10z" style="fill:var(--mute)"/></marker></defs>`+o;
  panel(b,b0,b1);
}
const ang=(a,b)=>Math.acos(Math.min(1,Math.max(-1,dot(a,b))))*180/Math.PI;
function panel(b,b0,b1){
  $('gv').textContent=gamma.toFixed(2);
  $('bars').innerHTML=b.map((v,i)=>{const wpc=Math.abs(v)*50,left=v<0?50-wpc:50;
    return`<div class="bar"><span>Gene ${i+1}</span><div class="track"><div class="fill" style="left:${left}%;width:${wpc}%;background:var(--planeS)"></div></div><span class="num">${v>=0?'+':'−'}${Math.abs(v).toFixed(3)}</span></div>`}).join('');
  $('stats').innerHTML=`<span>Angle from mean difference (γ = 0)</span><span>${ang(b,b0).toFixed(1)}°</span><span>Angle from LDA (γ = 1)</span><span>${ang(b,b1).toFixed(1)}°</span><span>Principal components kept</span><span>${D.keep} of 3</span>`;
  for(const bt of $('presets').querySelectorAll('button'))bt.setAttribute('aria-pressed',String(Math.abs(+bt.dataset.g-gamma)<1e-9));
}
function varRows(){
  $('vars').insertAdjacentHTML('beforeend',[0,1,2].map(i=>`<span class="gn">Gene ${i+1}</span>`+[0,1].map(g=>`<div><label for="${prefix}-v${g}${i}">σ² <b data-explorer-id="vv${g}${i}" id="${prefix}-vv${g}${i}">${vars[g][i].toFixed(2)}</b></label><input type="range" class="c${g}" data-explorer-id="v${g}${i}" id="${prefix}-v${g}${i}" data-g="${g}" data-i="${i}" min="0.05" max="2.5" step="0.05" value="${vars[g][i]}" aria-label="${g?'Treatment':'Control'} variance of gene ${i+1}"></div>`).join('')).join(''));
}
varRows();
listen($('vars'),'input',e=>{const t=e.target;if(!t.dataset.g)return;const g=+t.dataset.g,i=+t.dataset.i;vars[g][i]=+t.value;$('vv'+g+i).textContent=vars[g][i].toFixed(2);rebuild(false)});
listen($('eqvar'),'click',()=>{for(const g of[0,1])for(const i of[0,1,2]){vars[g][i]=VAR0;$('v'+g+i).value=VAR0;$('vv'+g+i).textContent=VAR0.toFixed(2)}rebuild(false)});
function rebuild(view=true){D=prep(makeData());if(view)autoView();draw()}
listen($('g'),'input',e=>{gamma=+e.target.value;draw()});
listen($('r'),'input',e=>{rho=+e.target.value;$('rv').textContent=rho.toFixed(2);rebuild(false)});
listen($('n'),'input',e=>{nPer=+e.target.value;$('nv').textContent=nPer;rebuild()});
listen($('resample'),'click',()=>{seed=(seed*7919+13)%100003;rebuild()});
listen($('reset'),'click',()=>{autoView();draw()});
listen($('presets'),'click',e=>{const bt=e.target.closest('button');if(!bt)return;gamma=+bt.dataset.g;$('g').value=gamma;draw()});
let drag=null;
listen(fig,'pointerdown',e=>{drag=[e.clientX,e.clientY,az,el];fig.setPointerCapture(e.pointerId)});
listen(fig,'pointermove',e=>{if(!drag)return;az=drag[2]-(e.clientX-drag[0])*0.01;el=Math.max(-1.3,Math.min(1.3,drag[3]+(e.clientY-drag[1])*0.01));draw()});
listen(fig,'keydown',e=>{if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key))return;e.preventDefault();az+=(e.key==='ArrowLeft'?0.1:e.key==='ArrowRight'?-0.1:0);el=Math.max(-1.3,Math.min(1.3,el+(e.key==='ArrowUp'?0.1:e.key==='ArrowDown'?-0.1:0)));draw()});
const end=()=>{drag=null};listen(fig,'pointerup',end);listen(fig,'pointercancel',end);
const ro=new ResizeObserver(draw);ro.observe(fig);
rebuild();

return ()=>{controller.abort();ro.disconnect();};
}

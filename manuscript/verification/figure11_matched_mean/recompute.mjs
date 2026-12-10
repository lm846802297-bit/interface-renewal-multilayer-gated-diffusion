function mc(cells,reps,seed){
const n=4*cells,dx=.25/cells,D=[.7,1.2,.5,1],ts=[.25,.5,1,2],mat=[];
for(let g=0;g<8;g++){const M=new Float64Array(n*n),V=new Float64Array(n*n);for(let i=0;i<n;i++)V[i*n+i]=1;
for(let i=0;i<n-1;i++){const l=(i/cells)|0,r=((i+1)/cells)|0;if(l!==r&&!(g&(1<<l)))continue;
const rate=(l===r?D[l]:2/(1/D[l]+1/D[r]))/dx**2;
M[i*n+i]-=rate;M[(i+1)*n+i+1]-=rate;M[i*n+i+1]=M[(i+1)*n+i]=rate;}
for(let j=0;j<20*n*n;j++){let max=1e-12,p=0,q=0;for(let i=0;i<n;i++)for(let k=i+1;k<n;k++)if(Math.abs(M[i*n+k])>max){max=Math.abs(M[i*n+k]);p=i;q=k;}if(!q)break;
let a=M[p*n+p],b=M[q*n+q],x=M[p*n+q],phi=.5*Math.atan2(2*x,b-a),c=Math.cos(phi),s=Math.sin(phi);
for(let k=0;k<n;k++){let i=k*n+p,h=k*n+q,v=V[i],w=V[h];V[i]=c*v-s*w;V[h]=s*v+c*w;
if(k===p||k===q)continue;v=M[i];w=M[h];M[i]=M[p*n+k]=c*v-s*w;M[h]=M[q*n+k]=s*v+c*w;}
M[p*n+p]=c*c*a-2*c*s*x+s*s*b;M[q*n+q]=s*s*a+2*c*s*x+c*c*b;M[p*n+q]=M[q*n+p]=0;
}mat.push({V,d:Float64Array.from({length:n},(_,i)=>Math.min(0,M[i*n+i]))});}
function rng(){let a=seed=(seed+0x6D2B79F5)|0;a=Math.imul(a^(a>>>15),a|1);a^=a+Math.imul(a^(a>>>7),a|61);return (((a^(a>>>14))>>>0)+.5)/4294967296;}
function run(draws,w){let g=0,t=0,h=0;const ctr=[0,0,0],end=draws.map(a=>w?.8*a[0]**(1/1.4):0.7291386717105396*a[0]),p=new Float64Array(n),buf=new Float64Array(n),tmp=[];let i=Math.floor(.31*cells-.5),z=.31*cells-.5-i;p[i]=1-z;p[i+1]=z;
while(h<ts.length){let b=0;for(let j=1;j<3;j++)if(end[j]<end[b])b=j;let sample=end[b]>ts[h],X=sample?ts[h]:end[b];let {V,d}=mat[g];for(let k=0;k<n;k++){let x=0;for(let i=0;i<n;i++)x+=V[i*n+k]*p[i];buf[k]=x*Math.exp(d[k]*(X-t));}
for(let i=0;i<n;i++){let x=0;for(let k=0;k<n;k++)x+=V[i*n+k]*buf[k];p[i]=x;}t=X;
if(sample){tmp.push([0,1,2,3].map(l=>{let s=0;for(let k=0;k<cells;k++)s+=p[l*cells+k];return s;}));h++;}
else{g^=1<<b;const op=g&(1<<b),a=draws[b][++ctr[b]];if(a===undefined)throw 'draws';
end[b]+=w?(op?1.05*a**(1/1.8):.8*a**(1/1.4)):(op?0.9337510690748236*a:0.7291386717105396*a);}
}return tmp;}
const stats=ts.map(()=>({w:[0,0,0,0],e:[0,0,0,0],d2:[0,0,0,0]}));
for(let j=0;j<reps;j++){let u=[0,1,2].map(()=>Array.from({length:24},()=>-Math.log(rng())));const w=run(u,true),e=run(u,false);for(let i=0;i<ts.length;i++)for(let l=0;l<4;l++){stats[i].w[l]+=w[i][l];stats[i].e[l]+=e[i][l];stats[i].d2[l]+=(w[i][l]-e[i][l])**2;}}
return stats.map(({w,e,d2},i)=>{let wm=w.map(x=>x/reps),em=e.map(x=>x/reps),d=wm.map((x,j)=>x-em[j]),se=d.map((x,j)=>Math.sqrt((d2[j]/reps-x*x)/(reps-1)));return {t:ts[i],wm,em,d,se,rel:Math.hypot(...d)/Math.hypot(...wm)};});
}
const reps=8192, seed=0x281d7c25;
const results=[8,16].map(cells=>({cells_per_layer:cells, observations:mc(cells,reps,seed)}));
for (const {observations} of results) for (const {wm,em,se} of observations) {
  for (const p of [wm,em]) if(Math.abs(p.reduce((a,b)=>a+b,0)-1)>1e-8 || p.some(x=>x< -1e-10)) throw Error("probability check failed");
  if(se.some(x=>!Number.isFinite(x)||x<0)) throw Error("invalid paired standard error");
}
console.log(JSON.stringify({reps,seed,two_sided_normal_multiplier:1.96,results},null,2));

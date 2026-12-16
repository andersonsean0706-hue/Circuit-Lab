/* Educational lumped-element simulator. Backward Euler for C/L, Newton for semiconductors. */
(function(global){
 const exp=x=>x<28?Math.exp(x):Math.exp(28)*(1+x-28);
 const clamp=(v,a,b)=>Math.max(a,Math.min(b,v));
 function linear(A,b){let n=b.length;for(let i=0;i<n;i++){let k=i;for(let j=i+1;j<n;j++)if(Math.abs(A[j][i])>Math.abs(A[k][i]))k=j;[A[i],A[k]]=[A[k],A[i]];[b[i],b[k]]=[b[k],b[i]];let d=A[i][i];if(Math.abs(d)<1e-22)throw Error('電路矩陣無法求解');for(let h=i+1;h<n;h++)A[i][h]/=d;b[i]/=d;A[i][i]=1;for(let j=i+1;j<n;j++){let t=A[j][i];if(!t)continue;for(let h=i+1;h<n;h++)A[j][h]-=t*A[i][h];b[j]-=t*b[i]}}for(let i=n-1;i>=0;i--)for(let j=i+1;j<n;j++)b[i]-=A[i][j]*b[j];return b}
 function wave(gen,t){let f=gen.frequency||100,phase=((t*f)%1+1)%1,d=(gen.duty||50)/100,s=gen.wave==='square'?(phase<d?1:-1):gen.wave==='triangle'?1-4*Math.abs(phase-.5):gen.wave==='saw'?2*phase-1:Math.sin(2*Math.PI*t*f);return (gen.offset||0)+(gen.amplitude||0)*s}
 function pins(c){return c.pins||[c.a,c.b]}
 function solve(parts,config={},previous=null,dt=0,time=0){
 let instrumentLoads=[];if(config.scope?.enabled&&config.scope.ref!=null){for(let [i,n] of [config.scope.a,config.scope.b].entries())if(n!=null)instrumentLoads.push({id:'__scope'+i,type:'resistor',pins:[n,config.scope.ref],value:1e6})}if(config.meter?.enabled&&config.meter.a!=null&&config.meter.b!=null)instrumentLoads.push({id:'__meter',type:'resistor',pins:[config.meter.a,config.meter.b],value:1e7});if(instrumentLoads.length)parts=parts.concat(instrumentLoads);

 const pp=Array.from({length:62},(_,i)=>i),root=i=>pp[i]===i?i:pp[i]=root(pp[i]),join=(a,b)=>pp[root(a)]=root(b);
 for(let c of parts)if(c.type==='wire'||c.type==='switch'&&c.closed)join(...pins(c));
 let pos=root(config.main?.a??60),neg=root(config.main?.b??61);if(pos===neg&&config.power)return {error:'電源軌短路：已停止模擬',values:{},currents:{},state:{}};
 const active=new Set([pos,neg]);for(let c of parts)for(let n of pins(c))active.add(root(n));
 const gen=config.gen,aux=config.aux;for(let src of [gen,aux])if(src?.enabled&&src.a!=null&&src.b!=null){active.add(root(src.a));active.add(root(src.b));if(root(src.a)===root(src.b))return {error:'儀器輸出端短路，請重新接線',values:{},currents:{},state:{}}}
 let fixed=new Map([[neg,0]]);if(config.power)fixed.set(pos,config.voltage||0);let free=[...active].filter(n=>!fixed.has(n)),indices=new Map(free.map((n,i)=>[n,i]));
 let x=free.map(n=>previous?.values?.[n]||0),N=x.length;const voltage=n=>fixed.has(root(n))?fixed.get(root(n)):x[indices.get(root(n))]||0;
 function device(c,vs){let v=vs[0]-vs[1],g=1/(c.value||1000),st=previous?.state?.[c.id]||{},type=c.type;
 if(type==='wire'||type==='switch')return vs.map(()=>0);
 if(type==='resistor'||type==='ldr')return[g*v,-g*v];
 if(type==='pot'){let ratio=clamp(c.ratio??.5,.001,.999),i=(vs[0]-vs[1])/(c.value*ratio),j=(vs[1]-vs[2])/(c.value*(1-ratio));return[i,-i+j,-j]}
 if(type==='capacitor'){let i=dt>0?c.value/dt*(v-(st.v||0)):0;return[i,-i]}
 if(type==='inductor'){let i=dt>0?((st.i||0)+dt/c.value*v)/(1+dt/c.value*(c.esr||1)):v/(c.esr||1);return[i,-i]}
 if(['led','diode','zener'].includes(type)){let i=type==='led'?.01*exp((v-c.value)/.08)-1e-12:1e-12*(exp(v/.026)-1);if(c.schottky)i=1e-7*(exp(v/.035)-1);if(type==='zener')i-=.001*exp((-v-c.value)/.04);return[i,-i]}
 if(type==='bjt'){let s=c.polarity==='pnp'?-1:1,thermal=c.darlington?.052:.026,be=s*(vs[1]-vs[2]),bc=s*(vs[1]-vs[0]),bf=c.beta||150,af=bf/(bf+1),ar=.5,If=1e-14*(exp(be/thermal)-1),Ir=1e-14*(exp(bc/thermal)-1);return[s*(af*If-Ir),s*((1-af)*If+(1-ar)*Ir),s*(-If+ar*Ir)]}
 if(['mosfet','jfet','igbt'].includes(type)){let s=c.polarity==='p'?-1:1,D=s*vs[0],G=s*vs[1],S=s*vs[2],direction=1;if(D<S){[D,S]=[S,D];direction=-1}let over=G-S-(c.vth??2),vds=D-S,k=c.k||.005;let I=over<=0?0:k*(vds<over?over*vds-vds*vds/2:over*over/2);I*=1+.01*vds;let body=type==='mosfet'?1e-12*(exp(s*(vs[2]-vs[0])/.026)-1):0;I=s*direction*I-s*body;return[I,0,-I]}
 if(type==='gate'){let V=vs[3]-vs[4];if(V<1)return [0,0,(vs[2]-vs[4])*1e-9,0,-(vs[2]-vs[4])*1e-9];let a=vs[0]-vs[4]>V*.5,b=vs[1]-vs[4]>V*.5;let high=({AND:a&&b,OR:a||b,NAND:!(a&&b),NOR:!(a||b),XOR:a!==b,XNOR:a===b,NOT:!a})[c.gate];let i=(vs[2]-(high?vs[3]:vs[4]))/100;return[0,0,i,high?-i:0,high?0:-i]}
 if(type==='opamp'){let vp=vs[3],vn=vs[4],vo=vs[2],i=(vo-(vp+vn)/2-(vs[0]-vs[1])*1e4)/75;if(vp-vn<.2)i=(vo-vn)/75;else i+=1e5*(Math.max(0,vo-vp+.05)-Math.max(0,vn+.05-vo));return[0,0,i,-i/2,-i/2]}
 return vs.map(()=>0)
 }
 let converged=false,error=null;
 try{for(let iter=0;iter<140;iter++){
 let A=free.map((_,i)=>free.map((_,j)=>i===j?1e-10:0)),b=free.map(()=>0);
 function stamp(ns,is,jac){for(let row=0;row<ns.length;row++){let ri=indices.get(root(ns[row]));if(ri===undefined)continue;let off=is[row];for(let col=0;col<ns.length;col++){let g=jac[row][col];off-=g*voltage(ns[col]);let ci=indices.get(root(ns[col]));if(ci!==undefined)A[ri][ci]+=g;else b[ri]-=g*voltage(ns[col])}b[ri]-=off}}
 for(let c of parts){if(c.type==='wire'||c.type==='switch')continue;let ns=pins(c),vs=ns.map(voltage),is=device(c,vs),jac=ns.map(()=>ns.map(()=>0));for(let j=0;j<ns.length;j++){let dv=1e-6,vs2=vs.slice();vs2[j]+=dv;let ii=device(c,vs2);for(let k=0;k<ns.length;k++)jac[k][j]=(ii[k]-is[k])/dv}stamp(ns,is,jac)}
 for(let src of [gen,aux])if(src?.enabled&&src.a!=null&&src.b!=null){let target=src===gen?wave(src,time):src.voltage||0,g=1/(src===gen?50:.1),v=voltage(src.a)-voltage(src.b),i=g*(v-target);stamp([src.a,src.b],[i,-i],[[g,-g],[-g,g]])}
 let nx=linear(A,b),err=Math.max(0,...nx.map((v,i)=>Math.abs(v-x[i])));if(!nx.every(Number.isFinite))throw Error('數值超出範圍');let damping=err>.4?.4/err:1;x=x.map((v,i)=>v+damping*(nx[i]-v));if(err<1e-6){converged=true;break}}
 }catch(e){error=e.message}
 let values=Object.fromEntries(pp.map((_,i)=>[i,voltage(i)])),currents={},state={},supplyCurrent=0;for(let c of parts){let ns=pins(c),vs=ns.map(voltage),is=device(c,vs);currents[c.id]=is[0];if(config.power)ns.forEach((n,i)=>{if(root(n)===pos)supplyCurrent+=is[i]});state[c.id]={v:vs[0]-vs[1],i:is[0]}}
 let adjacency={};function edge(a,b){(adjacency[a]??=[]).push(b);(adjacency[b]??=[]).push(a)}
 for(let c of parts){if(c.type==='switch'&&!c.closed||c.type==='capacitor'&&!dt)continue;let ns=pins(c);if(c.type==='gate'||c.type==='opamp'){edge(root(ns[2]),root(ns[4]));edge(root(ns[3]),root(ns[4]));continue}for(let i=1;i<ns.length;i++)edge(root(ns[0]),root(ns[i]))}
 for(let src of [gen,aux])if(src?.enabled&&src.a!=null&&src.b!=null)edge(root(src.a),root(src.b));let reached=new Set(config.power?[pos,neg]:[neg]),todo=[...reached];while(todo.length){let n=todo.pop();for(let m of adjacency[n]||[])if(!reached.has(m)){reached.add(m);todo.push(m)}}
 let grounded=new Set(pp.map((_,i)=>i).filter(i=>reached.has(root(i))));return {values,currents,state,grounded,supplyCurrent,error:error||(!converged?'電路未收斂：請檢查供電、回授或接腳':null)}
 }
 function simulate(parts,config,options={}){let window=options.window||.01,count=options.count||600,f=config.gen?.enabled?config.gen.frequency||100:0,steps=Math.max(count,Math.ceil(window*f*100)),max=12000;if(steps>max)throw Error('時間窗內頻率過高：請縮短時間軸（最多 12000 步）');let dt=window/steps,samples=[],prev=options.initial||null;for(let step=0;step<=steps;step++){let t=step*dt,out=solve(parts,config,prev,step===0?Math.min(dt,1e-12):dt,t);if(out.error)throw Error(out.error+'（t='+t.toPrecision(3)+' s）');prev=out;if(step===steps||Math.floor(step*count/steps)!==Math.floor((step-1)*count/steps))samples.push({t,values:out.values});}return {samples,last:prev,dt}}
 const API={solve,simulate,wave};if(typeof module!=='undefined')module.exports=API;else global.CircuitEngine=API;
})(typeof self!=='undefined'?self:this);

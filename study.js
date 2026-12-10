"use strict";

const byId = id => document.getElementById(id);
const buttons = selector => Array.from(document.querySelectorAll(selector));
const state = {
  mode: "impact", impactTime: 0, airTime: 0, active: false,
  cut: true, layer: "heat", offset: 18, thermalView: "cut", outlet: "all", rear: false, helmet: "ours", coolOnly: false,
  yaw: 0, pitch: 0, zoom: 1
};
const airColors = [[0,.44,.89],[.10,.66,.80],[.96,.62,.12],[.90,.30,.15]];
const fluxColors = [[.30,.55,.95],[.15,.70,.62],[.95,.68,.20],[.90,.30,.18]];
const fixtureColors = {
  shell:[.29,.30,.32], head:[.64,.65,.68], bar:[.82,.83,.85],
  liner:[.90,.91,.92], linerCap:[.96,.96,.97], outer:[.66,.75,.85], outerCap:[.76,.84,.92]
};
let impact, thermal, canvases, animation = 0, lastFrame = 0;
let thermalTrails;
// Driving conditions. The Fluent case is 35 Pa with 25 °C air and a 35 °C scalp. Project rule: vent
// pressure difference = ΔCp · ½ρv² with ΔCp = 1 (245 Pa at 20 m/s), so 35 Pa is 7.56 m/s.
// From the paired Gyroid runs at 35 and 245 Pa (1.8 mm): flow ∝ Δp^0.50, scalp heat ∝ Δp^0.34.
// Scalp heat scales with (35 − T_air) for forced convection with constant properties.
const RHO_HALF = .6125, BASE_PA = 35, BASE_KMH = 3.6*Math.sqrt(BASE_PA/RHO_HALF), FIT_KMH = [BASE_KMH, 72];
const cond = {kmh: BASE_KMH, air: 25, flowR: 1, heatR: 1, hR: 1, rise: 1, airK: 1};
// Baseline: our own helmet with the air channels, Gyroid inserts and front inlet filled with EPS. No air moves
// inside it, so each scalp point loses heat only by conduction through the filled EPS (thickness measured
// along the head normal up to the shell, tools/build_baseline.py) and the shell, then by convection to the
// passing air: q = (35 °C − T_air) / (t_EPS/k_EPS + t_shell/k_shell + 1/h_out).
// h_out: Whitaker's sphere correlation, D = 0.30 m, air at 25 °C.
const K_EPS = .034, K_SHELL = .6, SCALP_AREA = .0199; // W/mK, W/mK, m² of CFD scalp surface
function outsideH() {
  const v=cond.kmh/3.6, d=.30, nu=1.56e-5, k=.0262, pr=.71, re=v*d/nu;
  return (2+(.4*re**.5+.06*re**(2/3))*pr**.4)*k/d;
}
function baselineFlux() {
  const h=outsideH(), b=thermal.baseline;
  return b.eps_mm.map((t,i)=>(35-cond.air)/(t/1000/K_EPS+b.shell_mm[i]/1000/K_SHELL+1/h));
}
function baselineHeat() {
  const q=baselineFlux();
  return q.reduce((s,v)=>s+v,0)/q.length*SCALP_AREA;
}
// Person: Gagge two-node thermoregulation (Gagge et al. 1986, constants as in pythermalcomfort).
// Core held at 37.0 °C. Skin blood flow (L/h·m²) = (6.3 + 120·max(0, T_core − 36.8)) / (1 + 0.5·max(0, 33.7 − T_skin)),
// limited to 0.5–90; core-to-skin conductance K = 5.28 + 1.163·blood flow (W/m²K).
// The skin settles where K·(T_core − T_skin) = U·(T_skin − T_air), with U the helmet's heat transfer coefficient.
// Sweating is not modelled.
const CORE = 37.0;
function skinTemp(U) {
  let t = 34;
  for (let n = 0; n < 60; n++) {
    const flow = clamp((6.3 + 120*Math.max(0, CORE-36.8)) / (1 + .5*Math.max(0, 33.7-t)), .5, 90);
    const k = 5.28 + 1.163*flow;
    t = .5*t + .5*(k*CORE + U*cond.air)/(k + U);
  }
  return t;
}
// Scalp zones of the CFD: forehead, crown, rear (areas in m²). Scalp points are split into the same three
// bands front to back by x.
const ZONE_AREA = [.0066353, .0065628, .0066918];
let zoneOf;
function zoneIndex() {
  if (zoneOf) return zoneOf;
  const xs = thermal.scalp.map(r => r[0]).sort((a,b) => a-b), n = xs.length;
  const cut1 = xs[Math.floor(n*2/3)], cut2 = xs[Math.floor(n/3)];
  zoneOf = thermal.scalp.map(r => r[0] >= cut1 ? 0 : r[0] >= cut2 ? 1 : 2);
  return zoneOf;
}
// Heat transfer coefficient per zone, W/m²K. Ours: Fluent zone heat at 10 K, scaled with speed.
// Baseline: mean conduction coefficient of the filled liner over the zone's points.
function zoneU(helmet) {
  if (helmet === "ours") return thermal.case.final.zones_W.map((w,z) => w/(ZONE_AREA[z]*10)*cond.hR);
  const z = zoneIndex(), h = outsideH(), b = thermal.baseline, sum = [0,0,0], cnt = [0,0,0];
  b.eps_mm.forEach((t,i) => { sum[z[i]] += 1/(t/1000/K_EPS + b.shell_mm[i]/1000/K_SHELL + 1/h); cnt[z[i]]++; });
  return sum.map((s,k) => s/cnt[k]);
}
function person(helmet) {
  const U = zoneU(helmet), T = U.map(skinTemp);
  const heat = U.reduce((s,u,z) => s + u*ZONE_AREA[z]*(T[z]-cond.air), 0);
  const area = ZONE_AREA.reduce((a,b) => a+b, 0);
  return {U, T, heat, forehead: T[0], scalp: T.reduce((s,t,z) => s + t*ZONE_AREA[z], 0)/area};
}
function setConditions() {
  const pa = RHO_HALF*(cond.kmh/3.6)**2, r = pa/BASE_PA;
  cond.pa = pa;
  cond.flowR = r**.5;
  cond.hR = r**.34;
  cond.heatR = cond.hR*(35-cond.air)/10;
  cond.rise = cond.heatR/cond.flowR;
}
const labelAnchors = {};
const clock = byId("time");

function colorAt(palette, value) {
  const n = clamp(value,0,1) * (palette.length - 1);
  const i = Math.min(Math.floor(n),palette.length - 2), fraction = n - i;
  return palette[i].map((v,k) => v + fraction * (palette[i+1][k] - v));
}

function camera(width,height) {
  const cos = Math.cos(state.yaw), sin = Math.sin(state.yaw);
  const lift = Math.sin(state.pitch), level = Math.cos(state.pitch);
  const isAir = state.mode === "thermal";
  const external=isAir && state.thermalView==="exterior";
  const view=impact[1].view, across=1.5*Math.max(view.size[0],view.size[1]), tall=1.32*view.size[2];
  return {
    right: [-sin,cos,0], up: [-lift*cos,-lift*sin,level], eye: [level*cos,level*sin,lift],
    center: isAir ? [external ? -4 : -6,0,external ? 36 : 34] : view.center,
    scale: Math.min(width/(isAir ? (external ? 470 : 500) : across),height/(isAir ? (external ? 400 : 330) : tall))*state.zoom
  };
}

function resetCamera() {
  const air = state.mode === "thermal";
  state.yaw = air ? state.thermalView==="cut" ? 1.22 : .78 : state.cut ? 1.44 : 1.10;
  state.pitch = air ? state.thermalView==="cut" ? .37 : .31 : state.cut ? .29 : .36;
  state.zoom = 1;
}

const DIRS = [["front","Front",1],["back","Back",-1],["left","Left",1],["right","Right",-1],["up","Top",1]];
function makeViewport(id,withTop=true) {
  const canvas = byId(id);
  const gpu = webRenderer(canvas);
  const layer = document.createElement("div");
  layer.className = "dirs";
  layer.setAttribute("aria-hidden","true");
  const tags = DIRS.filter(([key]) => withTop || key !== "up").map(([key,text,sign]) => {
    const tag = document.createElement("span");
    tag.className = "dir "+key;
    tag.textContent = text;
    layer.append(tag);
    return {tag,axis:key==="back" ? "front" : key==="right" ? "left" : key,sign};
  });
  const from = document.createElement("span");
  from.className = "view-from";
  layer.append(from);
  canvas.parentElement.append(layer);
  return {canvas,paint:gpu || softwareRenderer(canvas),gpu:!!gpu,tags,from};
}

// Pin the helmet's Front/Back/Left/Right/Top tags (wearer's left/right) around the model.
function placeDirs(view,axes,center,radius,c,w,h,minSide=.78) {
  for(const {tag,axis,sign} of view.tags){
    const a = axes[axis].map(v => v*sign);
    const p = center.map((v,k) => v+a[k]*radius);
    const [x,y] = viewProjection(p,c,w,h);
    const dot = u => u.reduce((s,v,k) => s+v*a[k],0);
    const side = Math.hypot(dot(c.right),dot(c.up)), facing = dot(c.eye);
    tag.style.left = clamp(100*x/w,7,93)+"%";
    tag.style.top = clamp(100*y/h,7,93)+"%";
    tag.style.opacity = side < minSide ? "0" : "1";
    tag.classList.toggle("far", facing < -.25);
  }
  const eye = c.eye, look = v => v.reduce((s,x,k) => s+x*eye[k],0);
  const sides = [["front",1,"front"],["front",-1,"rear"],["left",1,"left"],["left",-1,"right"],["up",1,"above"],["up",-1,"below"]];
  const [,,name] = sides.reduce((best,cur) => look(axes[cur[0]])*cur[1] > look(axes[best[0]])*best[1] ? cur : best);
  view.from.textContent = "View from the "+name;
}

function size(view) {
  const dpr = Math.min(devicePixelRatio||1,view.gpu ? 1.65 : 1.2);
  const rect = view.canvas.getBoundingClientRect();
  const w = Math.max(2,Math.round(rect.width*dpr)), h = Math.max(2,Math.round(rect.height*dpr));
  if (w !== view.canvas.width || h !== view.canvas.height) {
    view.canvas.width=w;
    view.canvas.height=h;
  }
  return {w,h,dpr};
}

function viewProjection(point,c,w,h) {
  const delta = point.slice(0,3).map((value,i) => value-c.center[i]);
  const dot = axis => axis.reduce((sum,value,i) => sum+value*delta[i],0)*c.scale;
  return [w/2+dot(c.right),h/2-dot(c.up)];
}

function timeBracket(times, when) {
  let a=0;
  while(a < times.length-2 && times[a+1] < when) a++;
  return [a,a+1,clamp((when-times[a])/(times[a+1]-times[a]),0,1)];
}

function paintImpact(view,data,index) {
  const {w,h,dpr}=size(view);
  const [a,b,f] = timeBracket(data.time,state.impactTime);
  const batches = Object.entries(data.meshes).filter(([part]) =>
    state.cut || !part.endsWith("Cap")
  ).filter(([part]) => state.cut || part !== "head").map(([part,src]) => {
    const length = src.p.length;
    const p = Float32Array.from(src.p,(v,j) => v + ((1-f)*src.delta[a*length+j]+f*src.delta[b*length+j])/25);
    const canCut = state.cut && part !== "bar" && !part.endsWith("Cap");
    const color = fixtureColors[part];
    return {m:{p,i:src.i,n:normals(p,src.i)},color,cut:canCut ? .135 : 2000,material:null};
  });
  const c = camera(w,h);
  view.paint(batches,null,c,w,h,dpr);
  placeDirs(view,data.view.axes,data.view.center,.6*Math.max(...data.view.size),c,w,h);
  const thick=(1-f)*data.thickness[a]+f*data.thickness[b];
  byId(index===0 ? "eps-thickness" : "gyro-thickness").textContent=thick.toFixed(1)+" mm";
}

function paintPlot() {
  const chart = byId("acceleration"), ctx = chart.getContext("2d");
  const dpr = Math.min(devicePixelRatio || 1,2), width = chart.clientWidth, height = chart.clientHeight;
  chart.width=width*dpr;
  chart.height=height*dpr;
  ctx.scale(dpr,dpr);
  const margin = {left:30,right:19,top:10,bottom:23};
  const x = t => margin.left+(t+.2)/10.2*(width-margin.left-margin.right);
  const y = g => margin.top+(284-g)/294*(height-margin.bottom-margin.top);
  ctx.font="11px system-ui";
  ctx.fillStyle="#86868b";
  for(const tick of [0,100,200,275]){
    ctx.strokeStyle=tick===275 ? "#d9a441" : "#e8e8ed";
    ctx.setLineDash(tick===275 ? [4,4] : []);
    ctx.beginPath();ctx.moveTo(margin.left,y(tick));ctx.lineTo(width-margin.right,y(tick));ctx.stroke();
    ctx.fillText(String(tick),0,y(tick)+4);
  }
  ctx.setLineDash([]);
  for(const tick of [0,2,4,6,8,10]){
    const label=tick===10 ? "10 ms" : String(tick);
    const labelX=tick===10 ? x(tick)-ctx.measureText(label).width : x(tick)-4;
    ctx.fillText(label,labelX,height-5);
  }
  impact.forEach((record,i) => {
    const points=record.graph.filter(([t]) => t>=-.2 && t<=10);
    ctx.strokeStyle=i===0 ? "#a1a1a6" : "#0071e3";ctx.lineWidth=1.6;
    ctx.beginPath();points.forEach(([t,g],j)=>j ? ctx.lineTo(x(t),y(g)) : ctx.moveTo(x(t),y(g)));ctx.stroke();
  });
  ctx.strokeStyle="#1d1d1f";ctx.lineWidth=1;
  ctx.beginPath();ctx.moveTo(x(state.impactTime),margin.top);ctx.lineTo(x(state.impactTime),height-margin.bottom);ctx.stroke();
}

function makeTrace(overlay,dotSize) {
  return {lines:[],lc:[],dots:[],dc:[],opacity:[],strands:[],smoke:[],overlay,dotSize};
}
function addLine(trace,a,b,c,d=c) { trace.lines.push(...a,...b); trace.lc.push(...c,...d); }
function addDot(trace,p,c,opacity=1) { trace.dots.push(...p); trace.dc.push(...c); trace.opacity.push(opacity); }
const AIR_COLORS = [[.16,.52,.95],[.50,.36,.86],[.86,.22,.56]];   // air in -> warmest air
let airRiseK = 10;                                                   // K, warmest path-line air above inlet (CFD)
function flowInk(T) { return colorAt(AIR_COLORS,(T-(thermal.case.tin-273.15))/airRiseK); }   // path-line T is in °C
function heatInk(q) { return colorAt(fluxColors,q/450); }
function heatArrow(trace,row) {
  const [x,y,z,q]=row, strength=clamp(q*cond.heatR/440,.12,1);
  const length=Math.hypot(x,y,z-18)||1;
  const axis=[x/length,y/length,(z-18)/length];
  const start=[x,y,z], end=start.map((v,k) => v+axis[k]*(5+9*strength));
  const ink=[.56-strength*.32,.58-strength*.32,.62-strength*.32];
  addLine(trace,start,end,ink);
  const wing=[axis[2]*3,0,-axis[0]*3];
  for(const dir of [-1,1])addLine(trace,end,end.map((v,k) => v-axis[k]*4+dir*wing[k]),ink);
}

function prepareThermal() {
  const temps=thermal.routes.flatMap(r=>r.samples.map(s=>s[3])).sort((a,b)=>a-b);
  airRiseK=Math.max(.5,temps[Math.floor(temps.length*.98)]-(thermal.case.tin-273.15));
  const routes=thermal.routes.map(route=>{
    const curve=roundRoute(route.samples);
    const points=curve.filter((_,i)=>i%2===0||i===curve.length-1);
    const strand=(brightness,width)=>({points,width,inks:points.map(p=>flowInk(p[3]).map(v=>v*brightness))});
    const rear=route.samples.some(row=>row[4]===1&&row[0]<-74);
    return {...route,curve,rear,overview:strand(1,rear?1.7:1.3),focused:strand(1,2.3)};
  });
  labelAnchors.inlet=[thermal.inlets[1].center[0]+37,0,thermal.inlets[1].center[2]+14];
  const contacts=routes.flatMap(route => route.samples.filter(row => row[4]===1));
  const sample=contacts.reduce((a,b) => Math.abs(a[0]-8)<Math.abs(b[0]-8) ? a : b);
  labelAnchors.scalp=[sample[0],sample[1],sample[2]-17];
  thermal.outlets.forEach((port,i)=>{
    const key="out"+i;
    // Draw the marker above the end of the visualization trail, rooted at the CFD port centroid.
    labelAnchors[key]=[port.center[0]-6,port.center[1],port.center[2]+19];
    const marker=document.createElement("span");
    marker.className="outlet-dot";marker.dataset.anchor=key;marker.textContent=String(i+1);
    marker.setAttribute("aria-hidden","true");
    byId("outlet-markers").append(marker);
  });
  thermalTrails={routes,slices:buildSlices()};
}

function buildSlices() {
  const base=state.helmet==="baseline", z=zoneIndex(), who=person(base ? "baseline" : "ours");
  const h=outsideH(), b=thermal.baseline;
  return Object.fromEntries([18,-8].map(cut=>{
    const spots=makeTrace(true,3),arrows=makeTrace(true,3);
    thermal.scalp.forEach((row,i)=>{
      if(!(row[1]<=cut && row[1]>cut-65))return;
      const U=base ? 1/(b.eps_mm[i]/1000/K_EPS+b.shell_mm[i]/1000/K_SHELL+1/h) : row[3]/10*cond.hR;
      const q=U*(who.T[z[i]]-cond.air);
      addDot(spots,row.slice(0,3),heatInk(q),.9);
      if(!base && i%23===0 && q>52)heatArrow(arrows,[...row.slice(0,3),q/cond.heatR]);
    });
    return [cut,{spots,arrows}];
  }).concat([["all",(()=>{
    const spots=makeTrace(false,3), c=scalpCentre();
    thermal.scalp.forEach((row,i)=>{
      const U=base ? 1/(b.eps_mm[i]/1000/K_EPS+b.shell_mm[i]/1000/K_SHELL+1/h) : row[3]/10*cond.hR;
      const d=row.slice(0,3).map((v,k)=>v-c[k]), n=Math.hypot(...d)||1;
      addDot(spots,row.slice(0,3).map((v,k)=>v+d[k]/n*1.2),heatInk(U*(who.T[z[i]]-cond.air)),.95);
    });
    return {spots,arrows:makeTrace(false,3)};
  })()]]));
}
let scalpMid;
function scalpCentre() {
  if(scalpMid)return scalpMid;
  const n=thermal.scalp.length, m=[0,1,2].map(k=>thermal.scalp.reduce((s,r)=>s+r[k],0)/n);
  return scalpMid=[m[0],m[1],m[2]-70];
}
// Recolour and re-time everything for new driving conditions, and update the readouts.
function applyConditions() {
  setConditions();
  const f=thermal.case.final, mdot=thermal.outlets.reduce((s,p)=>s+p.massFlow,0)*cond.flowR;   // g/s
  const ours=person("ours"), base=person("baseline");
  const tout=cond.air+ours.heat/(mdot*1.006);
  cond.airK=(tout-cond.air)/(f.T_out-thermal.case.tin);         // path-line air rise, scaled like the outlet
  thermalTrails.slices=buildSlices();
  const t=v=>v.toFixed(1)+" °C";
  byId("speed-out").textContent=Math.round(cond.kmh)+" km/h";
  byId("air-out").textContent=cond.air.toFixed(0)+" °C";
  byId("in-ours").textContent=t(cond.air);
  byId("in-base").textContent="–";
  byId("out-ours").textContent=t(tout);
  byId("out-base").textContent="–";
  byId("flow-ours").textContent=(f.flow_L_per_s*cond.flowR).toFixed(2)+" L/s";
  byId("flow-base").textContent="–";
  byId("heat-ours").textContent=ours.heat.toFixed(1)+" W";
  byId("heat-base").textContent=base.heat.toFixed(2)+" W";
  byId("fh-ours").textContent=t(ours.forehead);
  byId("fh-base").textContent=t(base.forehead);
  byId("sk-ours").textContent=t(ours.scalp);
  byId("sk-base").textContent=t(base.scalp);
  const d=base.forehead-ours.forehead;
  byId("ratio").innerHTML=d>.05 ? "Ours keeps the forehead <em>"+d.toFixed(1)+" °C</em> cooler." : "Air as warm as skin: no cooling.";
  const outside=cond.kmh<FIT_KMH[0]-.6 || cond.kmh>FIT_KMH[1]+.6;
  byId("condition-status").textContent="Skin: two-node body model, core 37.0 °C, no sweating. Ours: Fluent heat transfer"+
    (outside ? ", extrapolated in speed." : ".")+" Baseline: same helmet filled solid, conduction only.";
  setLegend();queue();
}

function roundRoute(samples){
  // Smooth voxel turns over their immediate neighbours, retaining CFD endpoints and sampling times.
  const clean=samples.filter((row,i)=>i===0 || row[5]>samples[i-1][5]);
  const softened=clean.map((row,i)=>{
    if(i===0 || i===clean.length-1)return row;
    const extent=3,near=clean.slice(Math.max(0,i-extent),i+extent+1);
    const target=row.slice(0,3).map((_,axis)=>near.reduce((sum,r)=>sum+r[axis],0)/near.length);
    const shift=target.map((v,axis)=>v-row[axis]);
    const factor=Math.min(.93,1.9/(Math.hypot(...shift)||1));
    return [...row.slice(0,3).map((v,k)=>v+shift[k]*factor),...row.slice(3)];
  });
  return softened;
}

function tracerPosition(route,t) {
  let lo=0,hi=route.length-1;
  while(hi-lo>1){
    const middle=(lo+hi)>>1;
    if(route[middle][5]<t)lo=middle;else hi=middle;
  }
  const a=route[lo],b=route[hi], f=clamp((t-a[5])/(b[5]-a[5]||1),0,1);
  const before=route[Math.max(0,lo-1)],after=route[Math.min(route.length-1,hi+1)];
  const xyz=a.slice(0,3).map((v,k)=>{
    const m=(b[k]-before[k])*.5,n=(after[k]-a[k])*.5;
    const q=f*f,r=q*f;
    return (2*r-3*q+1)*v+(r-2*q+f)*m+(-2*r+3*q)*b[k]+(r-q)*n;
  });
  return [...xyz,a[3]+f*(b[3]-a[3])];
}

function exhaustPuff(origin,index,time){
  const seed=index*17.063+89.6;
  const phase=(1+time*.22+(index%18)/18+.024*Math.sin(seed))%1;
  const age=phase;
  const envelope=Math.sin(phase*Math.PI);
  const swirl=Math.sin(7.5*phase+seed)*(.22+age);
  const spread=Math.sin(seed*2.4)*age;
  return {
    position:[origin[0]-31*age-1,origin[1]+spread*8+swirl*4,
      origin[2]+37*age+swirl*3+Math.cos(seed)*age*6],
    size:7+18*age, opacity:.30*envelope, seed:seed+phase*1.8, color:[.93,.50,.24]
  };
}

function windTunnel(trace,time){
  thermal.inlets.forEach(({center},port)=>{
    for(let line=-1;line<=1;line++){
      const phase=line*.13+port*.21;
      const elevation=line*8+(port-1)*9;
      for(let j=0;j<29;j++){
        const t=(1+time*.31+j/29+phase)%1;
        const approach=clamp((t-.53)/.47,0,1);
        const blend=approach*approach*(3-2*approach);
        const wave=Math.sin(t*5-time*1.0+phase*7);
        const width=1-blend;
        const peak=Math.min(t*12,(1-t)*17,1);
        trace.smoke.push({
          position:[center[0]+(1-t)*148+1.5,
            center[1]+(line*9+1.9*wave)*width,
            center[2]+(elevation+1.25*wave)*width],
          size:(line===0?11:8.7)*(1-.34*blend),
          opacity:peak*(line===0?.69:.56),
          seed:port*3.6+line*.71+t*1.95-time*.29,
          color:[.60,.66,.74]
        });
      }
    }
  });
}

function airTrace() {
  const {routes,slices}=thermalTrails;
  const heat=state.layer==="heat",inside=state.thermalView==="cut";
  const trace=makeTrace(true,heat ? 4.3 : 5.0);
  if(state.helmet==="baseline"){
    const {spots}=slices[state.coolOnly ? "all" : state.offset];
    if(state.coolOnly)trace.overlay=false;
    trace.dots.push(...spots.dots);trace.dc.push(...spots.dc);trace.opacity.push(...spots.opacity);
    return trace;
  }
  if(!state.coolOnly)windTunnel(trace,state.airTime);
  if(!state.coolOnly)for(const [i,port] of thermal.outlets.entries()){
    if(state.outlet!=="all" && i!==Number(state.outlet))continue;
    for(let j=0;j<18;j++)trace.smoke.push(exhaustPuff(port.center,j+19*i,state.airTime));
  }
  if(!inside)return trace;
  if(state.coolOnly)trace.overlay=false;
  const {spots,arrows}=slices[state.coolOnly ? "all" : state.offset];
  if(heat){
    trace.dots.push(...spots.dots);trace.dc.push(...spots.dc);trace.opacity.push(...spots.opacity);
  }
  trace.lines.push(...arrows.lines);trace.lc.push(...arrows.lc);
  routes.forEach(({curve,outlet,rear,overview,focused},i)=>{
    if(state.outlet!=="all" && outlet!==Number(state.outlet))return;
    if(state.rear&&!rear)return;
    trace.strands.push(overview);
    const duration=curve.at(-1)[5];
    const count=rear ? 18 : 13;
    for(let j=0;j<count;j++){
      const t=((state.airTime*.103/duration+i*.083+j/count)%1)*duration;
      for(let k=0;k<4;k++){
        const p=tracerPosition(curve,Math.max(0,t-duration*k*.0025));
        const color=flowInk(p[3]);
        addDot(trace,p.slice(0,3),color,(1-k*.18)*.8);
      }
    }
  });
  return trace;
}

function paintThermal() {
  const view=canvases.air, {w,h,dpr}=size(view), c=camera(w,h);
  const inside=state.thermalView==="cut";
  const cut=inside ? state.offset : 2000, cutIndex=cut===18 ? 0 : 1, models=thermal.models;
  const only=state.coolOnly && inside;
  const batches=only ? [] : [
    {m:models.shell,color:[.29,.37,.45],cut,static:true,material:"carbon"},
    {m:models.visor,color:[.21,.37,.52],cut,static:true,material:"mirror"}
  ];
  if(only){
    batches.push({m:models.head,color:[.72,.73,.76],cut:2000,static:true},
      ...(state.helmet==="ours" ? [{m:models.gyroid,color:[.30,.64,.72],static:true,opacity:.28}] : []));
  }else if(inside){
    const ours=state.helmet==="ours";
    batches.push({m:models.head,color:[.66,.67,.70],cut,static:true},
      {m:models.liner,color:[.88,.89,.91],cut,static:true},
      ...(ours ? [{m:models.seal,color:[.74,.72,.70],cut,static:true},{m:models.gyroid,color:[.30,.64,.72],cut,static:true}] : []));
    const capColors=ours ? {shell:[.30,.31,.33],visor:[.42,.46,.50],liner:[.95,.95,.96],seal:[.84,.82,.80]} : {shell:[.30,.31,.33],visor:[.42,.46,.50]};
    if(!ours && thermal.baseline.caps[cutIndex])batches.push({m:thermal.baseline.caps[cutIndex],color:[.95,.95,.96],static:true,light:.42});
    for(const [name,color] of Object.entries(capColors)){
      const face=models[name].caps[cutIndex];
      if(face)batches.push({m:face,color,static:true,light:.42});
    }
  }
  view.paint(batches,airTrace(),c,w,h,dpr);
  placeDirs(view,{front:[1,0,0],left:[0,1,0],up:[0,0,1]},c.center,inside ? 190 : 205,c,w,h,.55);
  const portLabels=[];
  for(const label of buttons("[data-anchor]")){
    const key=label.dataset.anchor,[px,py]=viewProjection(labelAnchors[key],c,w,h);
    label.style.left=clamp(100*px/w,key==="inlet"?14:6,94)+"%";
    label.style.top=clamp(100*py/h+(key==="scalp"?8:-3),9,93)+"%";
    const focus=key.startsWith("out") && state.outlet!=="all";
    const hidden=(state.helmet==="baseline" && key!=="scalp")||(state.coolOnly && key!=="scalp")||state.zoom>1.55||(focus && key!=="out"+state.outlet);
    label.style.opacity=hidden?"0":"1";
    if(key.startsWith("out")&&!hidden)portLabels.push({label,x:100*px/w});
  }
  if(state.outlet==="all" && portLabels.length>1){
    portLabels.sort((a,b)=>a.x-b.x);
    const clearance = 100*23*dpr/w;
    const center=portLabels.reduce((sum,item)=>sum+item.x,0)/portLabels.length;
    const positions=portLabels.map(item=>item.x);
    for(let i=1;i<positions.length;i++)positions[i]=Math.max(positions[i],positions[i-1]+clearance);
    const shift=positions.reduce((sum,x)=>sum+x,0)/positions.length-center;
    portLabels.forEach(({label},i)=>{label.style.left=clamp(positions[i]-shift,6,94)+"%";});
  }
}

function syncLabels() {
  const t=state.impactTime;
  clock.value=t;
  byId("impact-time").textContent=t.toFixed(2)+" ms";
  byId("impact-play").textContent=state.mode==="impact" && state.active ? "Pause" : t>=10 ? "Replay" : "Play";
}

function draw() {
  if(state.mode==="impact"){
    paintImpact(canvases.eps,impact[0],0);
    paintImpact(canvases.gyro,impact[1],1);
    paintPlot();
  }else paintThermal();
  syncLabels();
}

function queue() { if(!animation)animation=requestAnimationFrame(update); }
function update(ts) {
  animation=0;
  if(state.active && !document.hidden){
    const elapsed=lastFrame ? Math.min(ts-lastFrame,80)/1000 : 0;
    if(state.mode==="impact"){
      state.impactTime=Math.min(10,state.impactTime+1.8*elapsed);
      if(state.impactTime>=10)state.active=false;
    } else state.airTime+=elapsed*cond.flowR;
  }
  lastFrame=ts;
  draw();
  if(state.active && !document.hidden)queue();
}

function chooseMode() {
  const next=location.hash==="#thermal" ? "thermal" : "impact";
  state.mode=next;
  state.active=next==="thermal" && !matchMedia("(prefers-reduced-motion: reduce)").matches;
  lastFrame=0;
  resetCamera();
  byId("impact-panel").hidden=next!=="impact";
  byId("thermal-panel").hidden=next!=="thermal";
  buttons("[data-nav]").forEach(a=>{
    if(a.dataset.nav===next)a.setAttribute("aria-current","page");
    else a.removeAttribute("aria-current");
  });
  queue();
}

function interact(view) {
  let drag=null;
  const c=view.canvas;
  c.tabIndex=0;
  c.addEventListener("pointerdown",e=>{
    drag={id:e.pointerId,x:e.clientX,y:e.clientY};
    c.setPointerCapture(e.pointerId);
  });
  c.addEventListener("pointermove",e=>{
    if(!drag || e.pointerId!==drag.id)return;
    state.yaw-=(e.clientX-drag.x)*.012;
    state.pitch=clamp(state.pitch+(e.clientY-drag.y)*.011,-1.42,1.42);
    drag.x=e.clientX;
    drag.y=e.clientY;
    queue();
  });
  for(const name of ["pointerup","pointercancel","lostpointercapture"])c.addEventListener(name,()=>{drag=null});
  c.addEventListener("wheel",e=>{
    e.preventDefault();state.zoom=clamp(state.zoom*Math.exp(-e.deltaY*.0018),.55,2.7);queue();
  },{passive:false});
  c.addEventListener("keydown",e=>{
    const keys={ArrowLeft:[-.18,0],ArrowRight:[.18,0],ArrowUp:[0,.16],ArrowDown:[0,-.16]};
    if(Object.hasOwn(keys,e.key)){
      e.preventDefault();
      state.yaw+=keys[e.key][0];state.pitch=clamp(state.pitch+keys[e.key][1],-1.42,1.42);
    }else if(e.key==="+" || e.key==="-")state.zoom=clamp(state.zoom*(e.key==="+" ? 1.15 : 1/1.15),.55,2.7);
    else return;
    queue();
  });
}

function setLegend() {
  const ours=state.helmet==="ours";
  byId("thermal-key").innerHTML='<span>Scalp heat flux</span><span>0</span><span class="gradient heat" aria-hidden="true"></span><span>≥450 W/m²</span>'+
    (ours ? '<span class="key-gap"></span><span>Air</span><span>'+cond.air.toFixed(1)+' °C</span><span class="gradient air" aria-hidden="true"></span><span>'+
      (cond.air+airRiseK*cond.airK).toFixed(1)+' °C</span>' : '<span class="key-gap"></span><span>No air inside</span>');
  byId("thermal-view-title").textContent=ours ? "Ours" : "Baseline";
  byId("thermal-view-subtitle").textContent=ours ? "Gyroid air channels over the scalp · Fluent CFD" : "Same helmet, channels and front inlet filled with EPS · conduction only";
}

function bindControls() {
  window.addEventListener("hashchange",chooseMode);
  window.addEventListener("resize",queue);
  document.addEventListener("visibilitychange",()=>{lastFrame=0;if(!document.hidden)queue()});
  byId("impact-play").addEventListener("click",()=>{
    if(!state.active && (state.impactTime>=10 || state.impactTime===impact[1].peakTime))state.impactTime=-.2;
    state.active=!state.active;lastFrame=0;queue();
  });
  clock.addEventListener("input",()=>{state.active=false;state.impactTime=Number(clock.value);queue()});
  byId("peak-jump").addEventListener("click",()=>{state.active=false;state.impactTime=impact[1].peakTime;queue()});
  byId("impact-cut").addEventListener("click",e=>{
    state.cut=!state.cut;e.currentTarget.setAttribute("aria-pressed",String(state.cut));resetCamera();queue();
  });
  buttons("[data-show]").forEach(button=>button.addEventListener("click",()=>{
    state.coolOnly=button.dataset.show==="cooling";
    buttons("[data-show]").forEach(b=>b.setAttribute("aria-pressed",String(b===button)));
    queue();
  }));
  buttons("[data-helmet]").forEach(button=>button.addEventListener("click",()=>{
    state.helmet=button.dataset.helmet;
    buttons("[data-helmet]").forEach(b=>b.setAttribute("aria-pressed",String(b===button)));
    applyConditions();
  }));
  byId("speed").addEventListener("input",e=>{cond.kmh=Number(e.target.value);applyConditions()});
  byId("air").addEventListener("input",e=>{cond.air=Number(e.target.value);applyConditions()});
  buttons("[data-reset]").forEach(button=>button.addEventListener("click",()=>{resetCamera();queue()}));
  Object.values(canvases).forEach(interact);
}

async function launch() {
  const [rawImpact,rawThermal]=await Promise.all([unzip(impactData),unzip(thermalData)]);
  impact=rawImpact.map(record=>({...record,meshes:Object.fromEntries(Object.entries(record.meshes).map(([key,src])=>
    [key,{...mesh(src),delta:arr(src.delta,Int16Array)}]))}));
  thermal={...rawThermal,models:Object.fromEntries(Object.entries(rawThermal.models).map(([key,src])=>
    [key,{...mesh(src),caps:(src.cuts||[]).map(c=>c?mesh(c):null)}]))};
  thermal.baseline={...rawThermal.baseline,caps:rawThermal.baseline.caps.map(c=>c?mesh(c):null)};
  canvases={eps:makeViewport("eps-view"),gyro:makeViewport("gyro-view"),air:makeViewport("thermal-view")};
  byId("base-peak").textContent=impact[0].peak.toFixed(2)+" g";
  byId("gyro-peak").textContent=impact[1].peak.toFixed(2)+" g";
  byId("inlet-callout").textContent="Air in · "+thermal.inlets.length+" inlets";
  byId("sources-body").innerHTML=
    "<p><strong>Impact.</strong> Two LS-DYNA runs (baseline: the coursework candidate helmet; ours: the final design): one 8.3 m/s rear-upper roll-bar strike. Time starts at first contact; shapes come from d3plot at 1 ms per frame. The section is the y = 0 cut of the undeformed mesh, moving with the elements. Curves are headform deceleration smoothed with a 0.35 ms running mean, the same post-processing as the LS-DYNA result files; the dashed line is the 275 g project limit. Both impact models contain only the shell and dual-density EPS; the Gyroid inserts were assessed separately in coupon tests.</p>"+
    "<p><strong>Airflow.</strong> Fluent CFD of the symmetric helmet with three Gyroid inserts, 0.9 mm mesh, "+thermal.case.pressure_Pa+
    " Pa driving pressure, laminar steady state. Paths are integrated from the cell velocity field, one past the front and one past the rear of the scalp for each exhaust, and slowed down for viewing. The smoke outside and the warm plumes only show direction. Geometry is the Fusion STL export, simplified for display; materials are rendered for appearance.</p>"+
    "<p><strong>Speed and air temperature.</strong> Only the 35 Pa, 25 °C case was solved with this geometry; other settings are scaled from it. Vent pressure is ΔCp · ½ρv² with ΔCp = 1 (the project's design rule: 245 Pa at 20 m/s), so the Fluent case is about "+BASE_KMH.toFixed(0)+" km/h. Airflow scales as Δp<sup>0.50</sup> and scalp heat as Δp<sup>0.34</sup>, fitted to the paired Gyroid runs at 35 and 245 Pa (1.8 mm mesh). Scalp heat is proportional to (35 °C − air temperature), and air-out temperature follows from the energy balance. Outside "+FIT_KMH.map(v=>v.toFixed(0)).join("–")+" km/h the scaling is an extrapolation.</p>"+
    "<p><strong>Baseline.</strong> Our own helmet with the air channels, Gyroid inserts and front inlet filled with EPS. With no air inside, the scalp can only lose heat by conduction through the liner and shell to the passing air. For each scalp point of the CFD the EPS thickness up to the shell was measured along the head normal (58–72 mm, median 63 mm; shell about 1.5 mm). Heat flux = (35 °C − air) / (t<sub>EPS</sub>/0.034 + t<sub>shell</sub>/0.6 + 1/h), with k in W/mK and h from Whitaker's sphere correlation (D = 0.30 m) at the driving speed. The total is over the same 0.0199 m² of scalp as the CFD. In both helmets the scalp under the liner away from the channels is treated the same way (no heat), so the comparison is like for like.</p>"+
    "<p><strong>Skin temperature.</strong> The scalp is not held at 35 °C here: each scalp zone (forehead, crown, rear) settles where the heat the body delivers equals what the helmet removes. Body side: Gagge two-node model (Gagge et al., 1986; constants as in pythermalcomfort): core 37.0 °C, core-to-skin conductance 5.28 + 1.163 × skin blood flow, with blood flow rising when the core is warm and falling when the skin is cool. Helmet side: ours uses the Fluent heat-transfer coefficient of each zone (zone heat at 10 K, scaled with speed); the baseline uses the conduction coefficient of the filled liner. Sweat evaporation is not modelled, so real skin under the baseline would be held lower by sweating.</p>"+
    "<p>Front, Back, Left and Right are from the wearer’s point of view.</p>";
  state.impactTime=impact[1].peakTime;
  prepareThermal();
  setConditions();
  byId("speed").value=BASE_KMH;
  bindControls();
  chooseMode();
  applyConditions();
  byId("sources").hidden=false;
  byId("loading").hidden=true;
  document.body.dataset.ready="true";
}

launch().catch(error=>{
  byId("loading").textContent="The 3D data could not load. Keep the page and all its files in one folder.";
  document.body.dataset.error=error.message;
  console.error(error);
});

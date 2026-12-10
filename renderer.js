"use strict";
// Compact mesh decoding and a shared renderer for the CFD and impact scenes.
const clamp = (value, low, high) => Math.max(low, Math.min(high, value));
const arr=(s,T)=>new T(Uint8Array.from(atob(s),c=>c.charCodeAt(0)).buffer);
async function unzip(s){const stream=new Blob([arr(s,Uint8Array)]).stream().pipeThrough(new DecompressionStream('gzip'));return JSON.parse(await new Response(stream).text())}
function mesh(src){
  const p=Float32Array.from(arr(src.p,Int16Array),n=>n/10),i=arr(src.i,Uint16Array);
  return {p,i,n:normals(p,i),caps:(src.caps||[]).map(c=>c?mesh(c):null)};
}
function normals(p,idx){
  const n=new Float32Array(p.length);
  for(let k=0;k<idx.length;k+=3){
    const a=idx[k]*3,b=idx[k+1]*3,c=idx[k+2]*3, ax=p[b]-p[a],ay=p[b+1]-p[a+1],az=p[b+2]-p[a+2], bx=p[c]-p[a],by=p[c+1]-p[a+1],bz=p[c+2]-p[a+2];
    const nx=ay*bz-az*by,ny=az*bx-ax*bz,nz=ax*by-ay*bx;
    for(const j of [a,b,c]){n[j]+=nx;n[j+1]+=ny;n[j+2]+=nz}
  }
  for(let j=0;j<n.length;j+=3){const d=Math.hypot(n[j],n[j+1],n[j+2])||1;n[j]/=d;n[j+1]/=d;n[j+2]/=d}
  return n;
}
const vertexSource = `
attribute vec3 p,n,col;
uniform vec3 ct,rt,up,eye;
uniform vec2 sc;
uniform float dotSize,point;
varying vec3 normal,ink,world;
void main(){
  vec3 d=p-ct;
  gl_Position=vec4(dot(rt,d)*sc.x,dot(up,d)*sc.y,-dot(eye,d)/1200.,1.);
  gl_PointSize=point>1.5 ? n.x*dotSize : dotSize;
  normal=n; ink=col; world=p;
}`;

const fragmentSource = `
precision highp float;
varying vec3 normal,ink,world;
uniform float clipY,lighting,point,material,opacity;
uniform vec3 eye;

float hash(vec2 p){return fract(sin(dot(p,vec2(125.7,73.3)))*43758.5453);}
float noise(vec2 p){
  vec2 i=floor(p),f=fract(p); f=f*f*(3.-2.*f);
  return mix(mix(hash(i),hash(i+vec2(1.,0.)),f.x),mix(hash(i+vec2(0.,1.)),hash(i+1.),f.x),f.y);
}
float fabric(vec2 uv){
  uv=vec2(uv.x+uv.y,uv.y-uv.x)*.1697;
  vec2 cell=floor(uv),f=fract(uv);
  float flip=step(2.,mod(cell.x+cell.y,4.));
  float band=mix(f.x,f.y,flip), fiber=mix(f.y,f.x,flip);
  float oval=pow(max(0.,sin(band*3.14159)),.6);
  float grain=.5+.5*sin(band*64.);
  return (.29+.67*oval+.09*grain)*mix(.79,1.,flip)*(.84+.16*sin(fiber*3.14159));
}
vec3 studio(vec3 r){
  float sky=smoothstep(-.4,.8,r.z);
  vec3 light=mix(vec3(.58,.60,.63),vec3(.97,.97,.98),sky);
  float key=exp(-pow((r.z+.42*r.x-.40)*7.,2.))*smoothstep(-.55,.3,r.y);
  float softbox=exp(-pow((r.x-.27)*4.7,2.))*smoothstep(.16,.52,r.z);
  float rim=exp(-pow((r.y+.48)*8.,2.))*smoothstep(-.18,.5,r.z);
  return min(light+key*vec3(.30)+softbox*vec3(.22)+rim*vec3(.10),vec3(1.));
}
void main(){
  if(world.y>clipY)discard;
  if(point>1.5){
    vec2 q=gl_PointCoord-.5;
    q=mat2(.91,.42,-.42,.91)*q;
    float d=length(q*vec2(1.,1.48));
    float seed=normal.z;
    vec2 domain=q*5.6+vec2(seed*.71,-seed*.23);
    float fog=.56*noise(domain)+.28*noise(domain*2.9+5.)+.16*noise(domain*6.1-3.);
    float a=(1.-smoothstep(.12,.54,d+(.42-fog)*.34))*smoothstep(.20,.79,fog)*normal.y;
    gl_FragColor=vec4(ink,a);
    return;
  }
  if(point>.5){
    float d=length(gl_PointCoord-.5)*2.;
    float a=(1.-smoothstep(.12,1.,d))*normal.y;
    gl_FragColor=vec4(ink,a);
    return;
  }
  vec3 N=normalize(normal+.00001);
  if(dot(N,eye)<0.)N=-N;
  vec3 L=normalize(vec3(.48,-.25,.94));
  float front=max(0.,dot(N,eye));
  float lambert=max(0.,dot(N,L));
  vec3 reflection=studio(reflect(-eye,N));
  vec3 result=ink*(.52+.36*lambert+.14*front)*(.86+.14*front);
  result+=.07*pow(max(0.,dot(N,normalize(L+eye))),24.);
  if(material>.5 && material<1.5){
    vec3 m=pow(abs(N),vec3(5.));m/=max(dot(m,vec3(1.)),.001);
    float weave=dot(m,vec3(fabric(world.yz),fabric(world.xz),fabric(world.xy)));
    vec3 body=vec3(.085,.108,.134)*(.48+.87*weave)*(.56+.60*lambert);
    result=body+reflection*(.05+.20*pow(1.-front,3.))*(.78+.36*weave);
  }
  if(material>1.5){
    float fresnel=.25+.52*pow(1.-front,2.);
    float strip=exp(-pow((reflect(-eye,N).z+.64*reflect(-eye,N).x+.05)*4.1,2.));
    result=vec3(.04,.06,.09)+reflection*vec3(.72,.82,.95)*(.22+.8*fresnel);
    result+=strip*vec3(.14,.17,.20);
    result+=pow(max(0.,dot(N,normalize(L+eye))),32.)*vec3(.21,.25,.29);
  }
  gl_FragColor=vec4(clamp(mix(ink,result,lighting),0.,1.),opacity);
}`;

const materialIds={carbon:1,mirror:2};
function webRenderer(canvas){
  const gl=canvas.getContext("webgl",{alpha:true,antialias:true,premultipliedAlpha:true,preserveDrawingBuffer:true});
  if(!gl)return null;
  const program=gl.createProgram();
  for(const [type,source] of [[gl.VERTEX_SHADER,vertexSource],[gl.FRAGMENT_SHADER,fragmentSource]]){
    const shader=gl.createShader(type);
    gl.shaderSource(shader,source);
    gl.compileShader(shader);
    if(!gl.getShaderParameter(shader,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(shader));
    gl.attachShader(program,shader);
  }
  gl.linkProgram(program);
  if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
  gl.useProgram(program);
  const uniforms=Object.fromEntries(["ct","rt","up","eye","sc","clipY","lighting","dotSize","point","material","opacity"].map(n=>[n,gl.getUniformLocation(program,n)]));
  const streams=["p","n","col"].map(name=>{
    const id=gl.getAttribLocation(program,name);
    gl.enableVertexAttribArray(id);
    return {id,buffer:gl.createBuffer()};
  });
  const cache=new WeakMap();
  function activate(buffers){
    buffers.forEach((buffer,index)=>{
      gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
      gl.vertexAttribPointer(streams[index].id,3,gl.FLOAT,false,0,0);
    });
  }
  function upload(data,staticMesh){
    const buffers=staticMesh ? streams.map(()=>gl.createBuffer()) : streams.map(s=>s.buffer);
    data.forEach((values,index)=>{
      gl.bindBuffer(gl.ARRAY_BUFFER,buffers[index]);
      gl.bufferData(gl.ARRAY_BUFFER,values,staticMesh ? gl.STATIC_DRAW : gl.DYNAMIC_DRAW);
    });
    activate(buffers);
    return buffers;
  }
  function drawMesh(batch){
    const {m,static:isStatic,color}=batch;
    if(isStatic&&cache.has(m)){activate(cache.get(m));return;}
    const length=m.i.length*3, positions=new Float32Array(length), normals=new Float32Array(length), inks=new Float32Array(length);
    for(let j=0;j<m.i.length;j++){
      const src=m.i[j]*3,dst=j*3,ink=batch.faceColors?.[Math.floor(j/3)]||color;
      for(let k=0;k<3;k++){positions[dst+k]=m.p[src+k];normals[dst+k]=m.n[src+k];inks[dst+k]=ink[k];}
    }
    const buffers=upload([positions,normals,inks],isStatic);
    if(isStatic)cache.set(m,buffers);
  }
  function unlit(pos,colors,mode,point,size,attrs){
    if(!pos.length)return;
    const positions=new Float32Array(pos);
    upload([positions,attrs||new Float32Array(positions.length),new Float32Array(colors)],false);
    gl.uniform1f(uniforms.point,point);
    gl.uniform1f(uniforms.dotSize,size);
    gl.drawArrays(mode,0,positions.length/3);
  }
  return function(batches,trace,c,w,h,dpr){
    gl.viewport(0,0,w,h);
    gl.enable(gl.DEPTH_TEST);gl.depthMask(true);gl.depthFunc(gl.LEQUAL);gl.disable(gl.BLEND);
    gl.clearColor(0,0,0,0);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
    gl.uniform3fv(uniforms.ct,c.center);gl.uniform3fv(uniforms.eye,c.eye);gl.uniform3fv(uniforms.rt,c.right);
    gl.uniform3fv(uniforms.up,c.up);gl.uniform2f(uniforms.sc,2*c.scale/w,2*c.scale/h);
    gl.uniform1f(uniforms.point,0);gl.uniform1f(uniforms.dotSize,1);
    gl.uniform1f(uniforms.opacity,1);
    const meshPass=list=>{
      for(const batch of list){
        gl.uniform1f(uniforms.clipY,batch.cut??2000);gl.uniform1f(uniforms.lighting,batch.light??1);
        gl.uniform1f(uniforms.material,materialIds[batch.material]||0);gl.uniform1f(uniforms.opacity,batch.opacity??1);
        drawMesh(batch);
        gl.drawArrays(gl.TRIANGLES,0,batch.m.i.length);
      }
    };
    meshPass(batches.filter(b=>!(b.opacity<1)));
    // See-through meshes go last, over the air traces, without writing depth.
    const glass=batches.filter(b=>b.opacity<1);
    const drawGlass=()=>{
      if(!glass.length)return;
      gl.enable(gl.DEPTH_TEST);gl.depthMask(false);gl.enable(gl.BLEND);
      gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
      meshPass(glass);
      gl.uniform1f(uniforms.opacity,1);gl.depthMask(true);
    };
    if(!trace){drawGlass();return;}
    gl.uniform1f(uniforms.clipY,2000);gl.uniform1f(uniforms.lighting,0);gl.uniform1f(uniforms.material,0);
    gl.depthMask(false);gl.enable(gl.BLEND);gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    if(trace.smoke?.length){
      const pos=trace.smoke.flatMap(p=>p.position),white=trace.smoke.flatMap(p=>p.color);
      const attrs=new Float32Array(trace.smoke.flatMap(p=>[p.size*c.scale,p.opacity,p.seed]));
      unlit(pos,white,gl.POINTS,2,1,attrs);
    }
    if(trace.overlay)gl.disable(gl.DEPTH_TEST);
    const [ribbonVertices,ribbonColors]=ribbonTriangles(trace.strands||[],c,dpr);
    unlit(ribbonVertices,ribbonColors,gl.TRIANGLES,0,1);
    unlit(trace.lines,trace.lc,gl.LINES,0,1);
    const attrs=new Float32Array(trace.dots.length);
    for(let j=0;j<attrs.length;j+=3)attrs[j+1]=trace.opacity?.[j/3]??1;
    unlit(trace.dots,trace.dc,gl.POINTS,1,(trace.dotSize||3.8)*dpr,attrs);
    gl.depthMask(true);
    drawGlass();
  };
}

function ribbonTriangles(strands,c,dpr){
  const vertices=[],colors=[];
  for(const strand of strands){
    const {points,inks,width}=strand;
    let previous;
    points.forEach((p,i)=>{
      const a=points[Math.max(0,i-1)], b=points[Math.min(points.length-1,i+1)];
      const tx=b[0]-a[0],ty=b[1]-a[1],tz=b[2]-a[2];
      const [ex,ey,ez]=c.eye;
      const ux=ey*tz-ez*ty,uy=ez*tx-ex*tz,uz=ex*ty-ey*tx;
      const factor=width*dpr*.5/((Math.hypot(ux,uy,uz)||1)*c.scale);
      const edge=[ux*factor,uy*factor,uz*factor];
      const xyz=p.slice(0,3);
      const pair=[xyz.map((v,k)=>v-edge[k]),xyz.map((v,k)=>v+edge[k])];
      if(previous){
        vertices.push(...previous[0],...previous[1],...pair[0],...pair[0],...previous[1],...pair[1]);
        colors.push(...inks[i-1],...inks[i-1],...inks[i],...inks[i],...inks[i-1],...inks[i]);
      }
      previous=pair;
    });
  }
  return [vertices,colors];
}
function softwareRenderer(canvas){
 const ctx=canvas.getContext('2d');
 const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
 return function(batches,trace,c,w,h,dpr){
   ctx.clearRect(0,0,w,h);const faces=[];
   function project(v){const d=v.map((x,k)=>x-c.center[k]);return [w/2+dot(d,c.right)*c.scale,h/2-dot(d,c.up)*c.scale,dot(d,c.eye)]}
   for(const b of batches){
     const {p,i,n}=b.m;const world=[],view=[];
     for(let j=0;j<p.length;j+=3){world.push([p[j],p[j+1],p[j+2]]);view.push(project(world.at(-1)))}
     for(let j=0;j<i.length;j+=3){
       const ids=[i[j],i[j+1],i[j+2]],cut=b.cut??2000,sg=ids.map(y=>world[y][1]<=cut);
       if(!sg.some(Boolean))continue;let poly=[];
       for(let k=0;k<3;k++){const a=ids[k],q=ids[(k+1)%3];if(sg[k])poly.push(view[a]);if(sg[k]!==sg[(k+1)%3]){const f=(cut-world[a][1])/(world[q][1]-world[a][1]);poly.push(view[a].map((v,n)=>v+(view[q][n]-v)*f))}}
       const m=ids[0]*3,nx=n[m],ny=n[m+1],nz=n[m+2],sgn=(nx*c.eye[0]+ny*c.eye[1]+nz*c.eye[2])<0?-1:1;
       const lum=1+((.71+.28*Math.max(0,sgn*(nx*.35-ny*.28+nz*.92)))-1)*(b.light??1),rgb=b.faceColors?b.faceColors[j/3]:b.color;
       faces.push({z:poly.reduce((s,v)=>s+v[2],0)/poly.length,poly,color:'rgb('+rgb.map(x=>Math.round(clamp(x*lum,0,1)*255)).join(',')+')'});
     }
   }
   faces.sort((a,b)=>a.z-b.z);
   for(const f of faces){ctx.beginPath();f.poly.forEach((v,k)=>k?ctx.lineTo(v[0],v[1]):ctx.moveTo(v[0],v[1]));ctx.closePath();ctx.fillStyle=f.color;ctx.fill();ctx.lineWidth=.55;ctx.strokeStyle=f.color;ctx.stroke()}
   if(trace){
     for(const puff of trace.smoke||[]){
       const [x,y]=project(puff.position),r=puff.size*c.scale*.5;
       const tint=puff.color.map(v=>Math.round(v*255)).join(",");
       const fog=ctx.createRadialGradient(x,y,0,x,y,r);
       fog.addColorStop(0,"rgba("+tint+","+puff.opacity*.72+")");
       fog.addColorStop(1,"rgba("+tint+",0)");
       ctx.fillStyle=fog;
       ctx.fillRect(x-r,y-r,2*r,2*r);
     }
     for(const strand of trace.strands||[]){
       for(let i=1;i<strand.points.length;i++){
         const p=project(strand.points[i-1]),q=project(strand.points[i]);
         ctx.strokeStyle="rgb("+strand.inks[i].map(v=>v*255).join(",")+")";
         ctx.lineWidth=strand.width*dpr;ctx.lineCap="round";ctx.beginPath();
         ctx.moveTo(p[0],p[1]);ctx.lineTo(q[0],q[1]);ctx.stroke();
       }
     }
     for(const [points,arr,col] of [[false,trace.lines,trace.lc],[true,trace.dots,trace.dc]])for(let i=0;i<arr.length;i+=points?3:6){
       const p=project(arr.slice(i,i+3));const rgb='rgb('+col.slice(i,i+3).map(x=>x*255).join(',')+')';ctx.beginPath();
       if(points){ctx.globalAlpha=trace.opacity?.[i/3]??1;ctx.arc(p[0],p[1],(trace.dotSize||3.8)*.5*dpr,0,2*Math.PI);ctx.fillStyle=rgb;ctx.fill();ctx.globalAlpha=1}else{const q=project(arr.slice(i+3,i+6));ctx.moveTo(p[0],p[1]);ctx.lineTo(q[0],q[1]);ctx.strokeStyle=rgb;ctx.lineWidth=dpr;ctx.stroke()}
     }
   }
 };
}

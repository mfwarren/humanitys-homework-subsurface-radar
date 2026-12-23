'use strict';
// Orthographic camera in local horizontal and downward model coordinates.
// The sorted cell centres and visible faces are shared by WebGL and Canvas.
const clamp = (v, l, h) => Math.max(l, Math.min(h, v));
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const mix = (a, b, t) => a + (b - a) * t;
const stops = [
  [57, 93, 177],
  [30, 175, 202],
  [85, 225, 192],
  [255, 192, 102],
  [255, 243, 182],
];
function color(t) {
  const s = clamp(t, 0, 1) * 4,
    i = Math.min(3, Math.floor(s));
  return stops[i].map((v, j) => mix(v, stops[i + 1][j], s - i));
}
function screenCamera(w, h, r, cam, zScale) {
  const a = cam.az,
    e = cam.el,
    c = Math.cos(a),
    s = Math.sin(a),
    u = Math.cos(e),
    v = Math.sin(e);
  const right = [c, s, 0],
    down = [s * v, -c * v, u],
    toward = [s * u, -c * u, -v];
  const scale =
    cam.zoom *
    Math.min(
      (w - 65) / (2 * r * 1.42),
      (h - (w < 560 ? 166 : 148)) / (r * 2 * 1.42 * Math.abs(v) + 50 * zScale * u),
    );
  const ox = w / 2 + cam.dx,
    oy = h / 2 + cam.dy + (w < 560 ? 16 : -2);
  const p = (x, y, z) => [
    ox + (c * x + s * y) * scale,
    oy + (v * (s * x - c * y) + u * (z - 25) * zScale) * scale,
  ];
  return { right, down, toward, p, scale, ox, oy, stretch: zScale, w, h, r };
}
function drawLine(ctx, a, b, stroke, width = 1, dash = []) {
  ctx.beginPath();
  ctx.strokeStyle = stroke;
  ctx.lineWidth = width;
  ctx.setLineDash(dash);
  ctx.moveTo(...a);
  ctx.lineTo(...b);
  ctx.stroke();
  ctx.setLineDash([]);
}
function rasterizer(el) {
  const gl = el.getContext('webgl2', {
    alpha: true,
    antialias: true,
    depth: false,
    preserveDrawingBuffer: true,
  });
  if (!gl) return canvasRenderer(el);
  const program = gl.createProgram();
  for (const [type, source] of [
    [
      gl.VERTEX_SHADER,
      `#version 300 es
 layout(location=0) in vec3 corner;
 layout(location=1) in vec3 face;
 layout(location=2) in vec4 cell;
 uniform vec3 right,down,orientation;
 uniform vec2 origin,scale;
 uniform float stretch;
 uniform vec3 extent;
 uniform vec3 palette[5];
 out vec2 uv;
 out vec3 rgb;
 out float strength;
 void main(){
  vec3 v=cell.xyz+corner*orientation*extent;
  v.z=(v.z-25.)*stretch;
  gl_Position=vec4(origin+scale*vec2(dot(v,right),dot(v,down)),0.,1.);
  uv=face.xy;
  strength=cell.w;
  float t=clamp(cell.w*4.,0.,4.);
  vec3 a=palette[0],b=palette[1],c=palette[2],d=palette[3],e=palette[4];
  rgb=(t<1.?mix(a,b,t):t<2.?mix(b,c,t-1.):t<3.?mix(c,d,t-2.):mix(d,e,t-3.))*face.z/255.;
 }`,
    ],
    [
      gl.FRAGMENT_SHADER,
      `#version 300 es
 precision highp float;
 in vec2 uv;
 in vec3 rgb;
 in float strength;
 uniform float opacity;
 out vec4 outColor;
 void main(){
  vec2 d=(1.-abs(uv))/max(fwidth(uv),vec2(.001));
  float edge=1.-smoothstep(0.,.7,min(d.x,d.y));
  outColor=vec4(rgb+vec3(.075*edge),opacity*(.58+.42*strength));
 }`,
    ],
  ]) {
    const shader = gl.createShader(type);
    gl.shaderSource(shader, source);
    gl.compileShader(shader);
    if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(shader));
    gl.attachShader(program, shader);
  }
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
  gl.useProgram(program);
  const loc = (name) => gl.getUniformLocation(program, name);
  const corners = [];
  for (let d = 0; d < 3; d++)
    for (const [x, y] of [
      [-1, -1],
      [1, -1],
      [1, 1],
      [-1, -1],
      [1, 1],
      [-1, 1],
    ]) {
      const xyz = [1, 1, 1];
      xyz[(d + 1) % 3] = x;
      xyz[(d + 2) % 3] = y;
      corners.push(...xyz, x, y, [0.84, 0.66, 1.04][d]);
    }
  gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(corners), gl.STATIC_DRAW);
  for (let i = 0; i < 2; i++) {
    gl.enableVertexAttribArray(i);
    gl.vertexAttribPointer(i, 3, gl.FLOAT, false, 24, 12 * i);
  }
  const instances = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, instances);
  gl.enableVertexAttribArray(2);
  gl.vertexAttribPointer(2, 4, gl.FLOAT, false, 0, 0);
  gl.vertexAttribDivisor(2, 1);
  gl.enable(gl.BLEND);
  gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
  let data = new Float32Array(0);
  return (C, list, opacity) => {
    const { right, down, toward, ox, oy, w, h, scale, stretch } = C;
    gl.viewport(0, 0, el.width, el.height);
    gl.clearColor(0, 0, 0, 0);
    gl.clear(gl.COLOR_BUFFER_BIT);
    if (!list.length) return;
    if (data.length < list.length * 4) data = new Float32Array(list.length * 4);
    let n = 0;
    for (const q of list) {
      data[n++] = q.x;
      data[n++] = q.y;
      data[n++] = q.z;
      data[n++] = q.t;
    }
    gl.bufferData(gl.ARRAY_BUFFER, data.subarray(0, n), gl.DYNAMIC_DRAW);
    gl.uniform3fv(loc('right'), right);
    gl.uniform3fv(loc('down'), down);
    gl.uniform3fv(
      loc('orientation'),
      toward.map((x) => (x < 0 ? -1 : 1)),
    );
    gl.uniform2f(loc('origin'), (2 * ox) / w - 1, 1 - (2 * oy) / h);
    gl.uniform2f(loc('scale'), (2 * scale) / w, (-2 * scale) / h);
    gl.uniform3fv(loc('extent'), [0.4775 * C.step, 0.4775 * (C.stepY ?? C.step), 0.484 * C.dz]);
    gl.uniform3fv(loc('palette[0]'), stops.flat());
    gl.uniform1f(loc('opacity'), opacity);
    gl.uniform1f(loc('stretch'), stretch);
    gl.drawArraysInstanced(gl.TRIANGLES, 0, 18, list.length);
  };
}
function canvasRenderer(el) {
  const ctx = el.getContext('2d');
  return (C, list, opacity) => {
    ctx.setTransform(el.width / C.w, 0, 0, el.height / C.h, 0, 0);
    ctx.clearRect(0, 0, C.w, C.h);
    const faces = [0, 1, 2].map((d) => {
      const pts = [
        [-1, -1],
        [1, -1],
        [1, 1],
        [-1, 1],
      ].map(([x, y]) => {
        const q = [1, 1, 1];
        q[(d + 1) % 3] = x;
        q[(d + 2) % 3] = y;
        const v = q.map(
          (x, j) =>
            x *
            (C.toward[j] < 0 ? -1 : 1) *
            (j === 2 ? 0.484 * C.dz * C.stretch : 0.4775 * (j === 1 ? (C.stepY ?? C.step) : C.step)),
        );
        return [C.scale * dot(v, C.right), C.scale * dot(v, C.down)];
      });
      return pts;
    });
    for (const q of list) {
      const [x, y] = C.p(q.x, q.y, q.z),
        rgb = color(q.t);
      ctx.globalAlpha = opacity * (0.58 + 0.42 * q.t);
      for (let j = 0; j < 3; j++) {
        ctx.fillStyle = 'rgb(' + rgb.map((t) => Math.round(t * [0.84, 0.66, 1.04][j])).join(',') + ')';
        ctx.beginPath();
        for (const [a, b] of faces[j]) ctx.lineTo(x + a, y + b);
        ctx.closePath();
        ctx.fill();
      }
    }
  };
}

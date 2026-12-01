import { illinois } from "./zeta.js"

const TAIL = 40
const EIGHTH = Math.PI / 8

export function phi(ur, ui, nmax) {
  let re = 0
  let im = 0
  const e9 = Math.exp(9 * ur)
  const e5 = Math.exp(5 * ur)
  const e4 = Math.exp(4 * ur)
  const [c9, s9] = [Math.cos(9 * ui), Math.sin(9 * ui)]
  const [c5, s5] = [Math.cos(5 * ui), Math.sin(5 * ui)]
  const [c4, s4] = [Math.cos(4 * ui), Math.sin(4 * ui)]
  for (let n = 1; n <= nmax; n++) {
    const n2 = n * n
    const ar = 2 * Math.PI ** 2 * n2 * n2 * e9 * c9 - 3 * Math.PI * n2 * e5 * c5
    const ai = 2 * Math.PI ** 2 * n2 * n2 * e9 * s9 - 3 * Math.PI * n2 * e5 * s5
    const m = Math.exp(-Math.PI * n2 * e4 * c4)
    if (m === 0) break
    const qr = m * Math.cos(Math.PI * n2 * e4 * s4)
    const qi = -m * Math.sin(Math.PI * n2 * e4 * s4)
    re += ar * qr - ai * qi
    im += ar * qi + ai * qr
  }
  return [re, im]
}

export function contour(t, xMax) {
  const delta = EIGHTH * Math.min(1, 4 / Math.max(xMax, 1e-9))
  const theta = EIGHTH - delta
  const h = delta / 8
  const s = Math.sin(4 * delta)
  const U = 0.25 * Math.log(TAIL / (Math.PI * s)) + 0.25
  const nmax = Math.ceil(Math.sqrt(TAIL / (Math.PI * s))) + 2
  const n = Math.ceil(U / h)
  const u = new Float64Array(n)
  const gr = new Float64Array(n)
  const gi = new Float64Array(n)
  for (let k = 0; k < n; k++) {
    const x = k * h
    const [pr, pi] = phi(x, theta, nmax)
    const a = Math.exp(t * (x * x - theta * theta))
    const b = 2 * t * x * theta
    const er = a * Math.cos(b)
    const ei = a * Math.sin(b)
    u[k] = x
    gr[k] = er * pr - ei * pi
    gi[k] = er * pi + ei * pr
  }
  gr[0] /= 2
  gi[0] /= 2
  return { t, xMax, theta, h, u, gr, gi }
}

function power(r, i, k) {
  let pr = 1
  let pi = 0
  for (let j = 0; j < k; j++) [pr, pi] = [pr * r - pi * i, pr * i + pi * r]
  return [pr, pi]
}

export function ht(zr, zi, c, order = 0, scaled = false) {
  const sign = zr < 0 ? -1 : 1
  zr *= sign
  zi *= sign
  const { theta, h, u, gr, gi } = c
  const step = [Math.cos(zr * h), Math.sin(zr * h)]
  let rr = 1
  let ri = 0
  let sr = 0
  let si = 0
  for (let k = 0; k < u.length; k++) {
    const grow = zi === 0 ? 1 : Math.exp(-zi * u[k])
    const er = grow * rr
    const ei = grow * ri
    const dr = rr / grow
    const di = -ri / grow
    let [ur, ui] = [gr[k] * er - gi[k] * ei, gr[k] * ei + gi[k] * er]
    let [vr, vi] = [gr[k] * dr + gi[k] * di, gr[k] * di - gi[k] * dr]
    if (order) {
      const [ar, ai] = power(-theta, u[k], order)
      const [br, bi] = power(-theta, -u[k], order)
      ;[ur, ui] = [ur * ar - ui * ai, ur * ai + ui * ar]
      ;[vr, vi] = [vr * br - vi * bi, vr * bi + vi * br]
    }
    sr += ur + vr
    si += ui + vi
    ;[rr, ri] = [rr * step[0] - ri * step[1], rr * step[1] + ri * step[0]]
  }
  const mag = 0.5 * h * Math.exp(-theta * zr + (scaled ? EIGHTH * zr : 0))
  const cr = mag * Math.cos(theta * zi)
  const ci = -mag * Math.sin(theta * zi)
  const s = sign ** order
  return [s * (sr * cr - si * ci), s * (sr * ci + si * cr)]
}

export function htLine(c, x) {
  const { theta, h, gr, gi } = c
  const a = Math.abs(x)
  const cs = Math.cos(a * h)
  const sn = Math.sin(a * h)
  let rr = 1
  let ri = 0
  let s = 0
  for (let k = 0; k < gr.length; k++) {
    s += gr[k] * rr - gi[k] * ri
    const r = rr * cs - ri * sn
    ri = rr * sn + ri * cs
    rr = r
  }
  return h * Math.exp((EIGHTH - theta) * a) * s
}

export function realZeros(c, lo, hi, step = 0.05) {
  const f = (x) => htLine(c, x)
  const out = []
  let x0 = lo
  let f0 = f(lo)
  for (let x1 = lo + step; x1 <= hi + step / 2; x1 += step) {
    const f1 = f(x1)
    if (f0 * f1 < 0) out.push(illinois(f, x0, x1, f0, f1, 1e-13))
    x0 = x1
    f0 = f1
  }
  return out
}

export function newton(zr, zi, c, tol = 1e-12) {
  for (let k = 0; k < 50; k++) {
    const [ar, ai] = ht(zr, zi, c, 0, true)
    const [br, bi] = ht(zr, zi, c, 1, true)
    const d = br * br + bi * bi
    const qr = (ar * br + ai * bi) / d
    const qi = (ai * br - ar * bi) / d
    zr -= qr
    zi -= qi
    if (Math.hypot(qr, qi) < tol * Math.hypot(zr, zi)) break
  }
  return [zr, zi]
}

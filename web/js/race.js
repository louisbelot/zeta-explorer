import { conrey, gcd, primitiveCharacters } from "./characters.js"
import { sieve } from "./explicit.js"
import { lZeros } from "./lfunction.js"

export function squareRoots(q, a) {
  let n = 0
  for (let x = 0; x < q; x++) if ((x * x - a) % q === 0) n++
  return n
}

export function totient(q) {
  let n = 0
  for (let a = 1; a <= q; a++) if (gcd(a, q) === 1) n++
  return n
}

export function inducing(chi) {
  const f = chi.conductor
  for (const psi of primitiveCharacters(f)) {
    let same = true
    for (let m = 1; m < chi.q && same; m++) {
      if (gcd(m, chi.q) !== 1) continue
      const [a, b] = chi.value(m)
      const [c, d] = psi.value(m)
      same = Math.abs(a - c) + Math.abs(b - d) < 1e-9
    }
    if (same) return psi
  }
}

export function raceTerms(q, a, b) {
  if (gcd(a, q) !== 1 || gcd(b, q) !== 1 || (a - b) % q === 0) {
    throw new RangeError("a and b must be distinct residues coprime to q")
  }
  const seen = new Set()
  const out = []
  for (let n = 1; n < q; n++) {
    if (gcd(n, q) !== 1 || seen.has(n)) continue
    const chi = conrey(q, n)
    const bar = chi.conj()
    seen.add(n).add(bar.n)
    if (chi.isPrincipal) continue
    const [ar, ai] = chi.value(a)
    const [br, bi] = chi.value(b)
    const c = [ar - br, -(ai - bi)]
    if (Math.hypot(...c) < 1e-12) continue
    out.push({ chi, prim: inducing(chi), c })
  }
  return out
}

export function race(q, a, b, T) {
  const gamma = []
  const cr = []
  const ci = []
  let tail = 0
  for (const { chi, prim, c } of raceTerms(q, a, b)) {
    const lo = chi.isReal ? 0 : -T
    for (const g of lZeros(prim, lo, T)) {
      if (chi.isReal && g <= 0) continue
      gamma.push(g)
      cr.push(-2 * c[0])
      ci.push(-2 * c[1])
    }
    const sides = chi.isReal ? 1 : 2
    const omitted = (Math.log((prim.q * T) / (2 * Math.PI)) + 1) / (2 * Math.PI * T)
    tail += 4 * (c[0] ** 2 + c[1] ** 2) * sides * omitted
  }
  const order = gamma.map((_, i) => i).sort((i, j) => Math.abs(gamma[i]) - Math.abs(gamma[j]))
  const pick = (v) => Float64Array.from(order, (i) => v[i])
  const g = pick(gamma)
  const amp = Float64Array.from(order, (i) => Math.hypot(cr[i], ci[i]) / Math.hypot(0.5, gamma[i]))
  return {
    q, a, b, T,
    bias: squareRoots(q, b) - squareRoots(q, a),
    gamma: g, cr: pick(cr), ci: pick(ci), amp, tail,
  }
}

export function besselJ0(x) {
  x = Math.abs(x)
  const m = Math.ceil((x + 10 * Math.cbrt(x) + 30) / 2)
  let s = 0
  for (let k = 0; k < m; k++) s += Math.cos(x * Math.sin((Math.PI * (k + 0.5)) / m))
  return s / m
}

export function variance(R) {
  let v = R.tail
  for (const r of R.amp) v += r * r
  return v / 2
}

function cf(R, t) {
  let v = Math.exp((-R.tail * t * t) / 4)
  for (const r of R.amp) {
    v *= besselJ0(r * t)
    if (Math.abs(v) < 1e-300) return 0
  }
  return v
}

function grid(R) {
  const h = (2 * Math.PI) / (Math.abs(R.bias) + 40 * Math.sqrt(variance(R)))
  const vals = [1]
  for (let k = 1; k < 200000; k++) {
    const v = cf(R, h * k)
    vals.push(v)
    if (k % 64 === 0 && vals.slice(-64).every((y) => Math.abs(y) < 1e-17)) break
  }
  return { h, vals }
}

export function bias(R) {
  const { h, vals } = grid(R)
  let s = R.bias / 2
  for (let k = 1; k < vals.length; k++) s += (Math.sin(R.bias * h * k) / (h * k)) * vals[k]
  return 0.5 + (h * s) / Math.PI
}

export function pdf(R, us) {
  const { h, vals } = grid(R)
  return us.map((u) => {
    let s = vals[0] / 2
    for (let k = 1; k < vals.length; k++) s += Math.cos((R.bias - u) * h * k) * vals[k]
    return (h * s) / Math.PI
  })
}

export function explicitRace(R, logs, K = R.gamma.length, base = null) {
  return logs.map((L, i) => {
    let s = base ? base[i] : R.bias
    for (let k = 0; k < K; k++) {
      const g = R.gamma[k]
      const c = Math.cos(g * L)
      const d = Math.sin(g * L)
      const re = R.cr[k] * c - R.ci[k] * d
      const im = R.cr[k] * d + R.ci[k] * c
      s += (0.5 * re + g * im) / (0.25 + g * g)
    }
    return s
  })
}

export function observedRace(q, a, b, logs) {
  const xmax = Math.exp(Math.max(...logs))
  const phi = totient(q)
  const out = new Float64Array(logs.length)
  const powers = new Float64Array(logs.length)
  const ps = sieve(Math.floor(xmax))
  const pk = []
  for (const p of ps) {
    if (p * p > xmax) break
    for (let m = p * p; m <= xmax; m *= p) pk.push([m, Math.log(p)])
  }
  pk.sort((u, v) => u[0] - v[0])
  let j = 0
  let sq = 0
  let k = 0
  let diff = 0
  let lead = 0
  let ahead = 0
  let total = 0
  let last = Math.log(2)
  for (let i = 0; i < logs.length; i++) {
    const x = Math.exp(logs[i])
    while (k < ps.length && ps[k] <= x) {
      const p = ps[k++]
      const L = Math.log(p)
      if (lead > 0) ahead += L - last
      total += L - last
      last = L
      if (p % q === a % q) {
        diff += L
        lead++
      } else if (p % q === b % q) {
        diff -= L
        lead--
      }
    }
    while (j < pk.length && pk[j][0] <= x) {
      const [m, L] = pk[j++]
      if (m % q === a % q) sq -= L
      else if (m % q === b % q) sq += L
    }
    out[i] = (phi * diff) / Math.sqrt(x)
    powers[i] = (phi * sq) / Math.sqrt(x)
  }
  return { values: out, powers, ahead: total > 0 ? ahead / total : 0 }
}

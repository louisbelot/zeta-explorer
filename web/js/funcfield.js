const fields = new Map()

function mulx(code, f, p, m, pw) {
  const top = Math.floor(code / pw[m - 1]) % p
  let out = 0
  for (let i = m - 1; i >= 0; i--) {
    const lower = i ? Math.floor(code / pw[i - 1]) % p : 0
    out += ((lower - top * f[i]) % p + p) % p * pw[i]
  }
  return out
}

export function field(p, m) {
  const key = `${p},${m}`
  if (fields.has(key)) return fields.get(key)
  const q = p ** m
  const pw = Array.from({ length: m + 1 }, (_, i) => p ** i)
  for (let c = 0; c < p ** m; c++) {
    const f = Array.from({ length: m }, (_, i) => Math.floor(c / pw[i]) % p)
    if (m > 1 && f[0] === 0) continue
    const exp = new Int32Array(q - 1)
    let x = 1
    let n = 0
    for (; n < q - 1; n++) {
      if (n && x === 1) break
      exp[n] = x
      x = m === 1 ? (x * ((p - f[0]) % p)) % p : mulx(x, f, p, m, pw)
    }
    if (n < q - 1 || x !== 1) continue
    const log = new Int32Array(q).fill(-1)
    exp.forEach((v, i) => (log[v] = i))
    const zech = new Int32Array(q - 1)
    for (let i = 0; i < q - 1; i++) {
      const v = exp[i]
      const w = v - (v % p) + (((v % p) + 1) % p)
      zech[i] = log[w]
    }
    const F = { p, m, q, exp, log, zech }
    fields.set(key, F)
    return F
  }
  throw new Error(`no primitive polynomial of degree ${m} over F_${p}`)
}

export function mul(F, a, b) {
  if (a === 0 || b === 0) return 0
  return F.exp[(F.log[a] + F.log[b]) % (F.q - 1)]
}

export function add(F, a, b) {
  if (a === 0) return b
  if (b === 0) return a
  const z = F.zech[(F.log[b] - F.log[a] + F.q - 1) % (F.q - 1)]
  return z < 0 ? 0 : F.exp[(F.log[a] + z) % (F.q - 1)]
}

export function neg(F, a) {
  return a === 0 ? 0 : mul(F, a, F.p - 1)
}

export function chi(F, a) {
  return a === 0 ? 0 : F.log[a] % 2 ? -1 : 1
}

export function evalPoly(F, c, t) {
  let acc = 0
  for (let i = c.length - 1; i >= 0; i--) acc = add(F, mul(F, acc, t), c[i] % F.p)
  return acc
}

const norm = (a, p) => {
  const out = a.map((x) => ((x % p) + p) % p)
  while (out.length && out[out.length - 1] === 0) out.pop()
  return out
}
const deg = (a) => a.length - 1

export function pmul(a, b, p) {
  if (!a.length || !b.length) return []
  const out = new Array(a.length + b.length - 1).fill(0)
  a.forEach((x, i) => b.forEach((y, j) => (out[i + j] += x * y)))
  return norm(out, p)
}

const psub = (a, b, p) =>
  norm(Array.from({ length: Math.max(a.length, b.length) }, (_, i) => (a[i] ?? 0) - (b[i] ?? 0)), p)

const inv = (x, p) => {
  let r = 1
  for (let e = p - 2, b = x % p; e; e >>= 1, b = (b * b) % p) if (e & 1) r = (r * b) % p
  return r
}

export function pdivmod(a, b, p) {
  const r = [...a]
  const c = inv(b[b.length - 1], p)
  const qlen = Math.max(a.length - b.length + 1, 0)
  const quo = new Array(qlen).fill(0)
  for (let k = qlen - 1; k >= 0; k--) {
    const f = (r[k + b.length - 1] * c) % p
    quo[k] = f
    b.forEach((y, j) => (r[k + j] = (r[k + j] - f * y) % p))
  }
  return [norm(quo, p), norm(r, p)]
}

function powmod(a, e, f, p) {
  let out = [1]
  let b = pdivmod(a, f, p)[1]
  for (; e > 0; e = Math.floor(e / 2)) {
    if (e % 2) out = pdivmod(pmul(out, b, p), f, p)[1]
    b = pdivmod(pmul(b, b, p), f, p)[1]
  }
  return out
}

export function monics(p, n) {
  const out = []
  for (let c = 0; c < p ** n; c++) {
    out.push([...Array.from({ length: n }, (_, i) => Math.floor(c / p ** i) % p), 1])
  }
  return out
}

export function primes(a, p) {
  const out = []
  let f = [...a]
  for (let d = 1; deg(f) >= 1 && 2 * d <= deg(f); d++) {
    for (const P of monics(p, d)) {
      if (deg(f) < d) break
      if (!pdivmod(f, P, p)[1].length) {
        out.push(P)
        while (!pdivmod(f, P, p)[1].length) f = pdivmod(f, P, p)[0]
      }
    }
  }
  if (deg(f) >= 1) out.push(norm(f.map((x) => x * inv(f[f.length - 1], p)), p))
  return out.sort((x, y) => deg(x) - deg(y) || cmp(x, y))
}

function cmp(x, y) {
  for (let i = x.length - 1; i >= 0; i--) if (x[i] !== y[i]) return x[i] - y[i]
  return 0
}

function local(g, P, p) {
  if (P === null) {
    const lead = g[g.length - 1]
    return [-deg(g), powmodInt(lead, (p - 1) / 2, p) === 1 ? 1 : -1]
  }
  let v = 0
  for (;;) {
    const [quo, rem] = pdivmod(g, P, p)
    if (rem.length) {
      const s = powmod(rem, (p ** deg(P) - 1) / 2, P, p)
      return [v, s.length === 1 && s[0] === 1 ? 1 : -1]
    }
    g = quo
    v++
  }
}

function powmodInt(a, e, p) {
  let r = 1
  for (let b = ((a % p) + p) % p; e; e >>= 1, b = (b * b) % p) if (e & 1) r = (r * b) % p
  return r
}

export function roots(D, p) {
  return [[], norm(D, p), pmul([0, 1], D, p)]
}

const PAIRS = [[0, 1, 2], [0, 2, 1], [1, 2, 0]]

export function kodaira(e, P, p) {
  const vals = PAIRS.map(([i, j]) => local(psub(e[i], e[j], p), P, p)[0])
  const lo = Math.min(...vals)
  const hi = Math.max(...vals)
  const m0 = ((lo % 2) + 2) % 2
  const M0 = hi - (lo - m0)
  if (m0 === 1) {
    const n = 2 * (M0 - 1)
    return { kind: `I${n}*`, c: 4, disc: n + 6, cond: 2 }
  }
  if (M0 === 0) return { kind: "good", c: 1, disc: 0, cond: 0 }
  const [i, , k] = PAIRS[vals.indexOf(hi)]
  const split = local(psub(e[i], e[k], p), P, p)[1] === 1
  return { kind: `I${2 * M0}`, c: split ? 2 * M0 : 2, disc: 2 * M0, cond: 1 }
}

export function fibers(D, p) {
  const e = roots(D, p)
  const fin = new Map()
  for (const [i, j] of [[0, 1], [0, 2], [1, 2]]) {
    for (const P of primes(psub(e[i], e[j], p), p)) fin.set(P.join(","), P)
  }
  const places = [...fin.values()].sort((x, y) => deg(x) - deg(y) || cmp(x, y))
  return [...places, null].map((P) => ({ P, deg: P === null ? 1 : deg(P), ...kodaira(e, P, p) }))
}

const traceCache = new Map()

export function legendreTraces(F) {
  const key = `${F.p},${F.m}`
  if (traceCache.has(key)) return traceCache.get(key)
  const u = new Int8Array(F.q)
  const one = neg(F, 1)
  for (let x = 0; x < F.q; x++) u[x] = chi(F, x) * chi(F, add(F, x, one))
  const c = new Int8Array(F.q)
  for (let x = 0; x < F.q; x++) c[x] = chi(F, x)
  const a = new Int32Array(F.q)
  for (let t = 0; t < F.q; t++) {
    const nt = neg(F, t)
    let s = 0
    for (let x = 0; x < F.q; x++) if (u[x]) s += u[x] * c[add(F, x, nt)]
    a[t] = -s
  }
  traceCache.set(key, a)
  return a
}

function cubicTrace(F, A, B, C) {
  let s = 0
  for (let x = 0; x < F.q; x++) {
    const v = add(F, mul(F, add(F, mul(F, add(F, x, A), x), B), x), C)
    s += chi(F, v)
  }
  return -s
}

export function atInfinity(D, p) {
  const a2 = pmul(D, [p - 1, p - 1], p)
  const a4 = pmul(pmul(D, D, p), [0, 1], p)
  const k = Math.max(Math.ceil(deg(a2) / 2), Math.ceil(deg(a4) / 4))
  const at = (a, i) => (deg(a) === i * k ? a[i * k] : 0)
  return [at(a2, 2), at(a4, 4), 0]
}

export function powerSum(D, p, m) {
  const F = field(p, m)
  const a = legendreTraces(F)
  let s = 0
  for (let t = 0; t < F.q; t++) {
    if (a[t]) s += chi(F, evalPoly(F, D, t)) * a[t]
  }
  const [A, B, C] = atInfinity(D, p)
  return s + cubicTrace(F, A, B, C)
}

function newton(S) {
  const c = [1n]
  for (let k = 1; k <= S.length; k++) {
    let num = 0n
    for (let m = 1; m <= k; m++) num += BigInt(S[m - 1]) * c[k - m]
    if (num % BigInt(k)) throw new Error("power sums do not give an integer polynomial")
    c.push(num / BigInt(k))
  }
  return c
}

function sign(c, N, q) {
  let eps = null
  for (let k = Math.floor(N / 2) + 1; k <= Math.min(N, c.length - 1); k++) {
    const a = c[k]
    const b = q ** BigInt(2 * k - N) * c[N - k]
    if (b === 0n) {
      if (a !== 0n) throw new Error("functional equation fails")
      continue
    }
    const e = a === b ? 1 : a === -b ? -1 : null
    if (e === null || (eps !== null && e !== eps)) throw new Error("functional equation fails")
    eps = e
  }
  if (N % 2 === 0 && c.length > N / 2 && c[N / 2] !== 0n) {
    if (eps === -1) throw new Error("odd functional equation with a central coefficient")
    eps = 1
  }
  return eps
}

export function lpoly(D, p) {
  const fib = fibers(D, p)
  const N = fib.reduce((s, f) => s + f.deg * f.cond, 0) - 4
  const q = BigInt(p)
  const S = []
  for (let m = 1; ; m++) {
    S.push(powerSum(D, p, m))
    if (m <= Math.floor(N / 2) && m < N) continue
    const c = newton(S.slice(0, N))
    const eps = N === 0 ? 1 : sign(c, N, q)
    if (eps === null) continue
    while (c.length < N + 1) c.push(0n)
    for (let k = Math.floor(N / 2) + 1; k <= N; k++) c[k] = BigInt(eps) * q ** BigInt(2 * k - N) * c[N - k]
    return { q: p, c, eps, fibers: fib }
  }
}

export function divideRoot(c, a) {
  const out = []
  let acc = 0n
  for (const ck of c) {
    acc = ck + a * acc
    out.push(acc)
  }
  return [out.slice(0, -1), out[out.length - 1]]
}

export function order(c, a) {
  let r = 0
  while (c.length > 1) {
    const [quo, rem] = divideRoot(c, a)
    if (rem !== 0n) break
    c = quo
    r++
  }
  return [r, c]
}

const gcd = (a, b) => {
  a = a < 0n ? -a : a
  b = b < 0n ? -b : b
  while (b) [a, b] = [b, a % b]
  return a
}

export function fraction(n, d) {
  if (d < 0n) [n, d] = [-n, -d]
  const g = gcd(n, d) || 1n
  return [n / g, d / g]
}

export function bsd(D, p) {
  const L = lpoly(D, p)
  const q = BigInt(p)
  const [rank, rest] = order(L.c, q)
  let num = 0n
  const den = q ** BigInt(rest.length - 1)
  rest.forEach((ck, k) => (num += ck * q ** BigInt(rest.length - 1 - k)))
  const disc = L.fibers.reduce((s, f) => s + f.deg * f.disc, 0)
  const chiSurface = disc / 12
  const tamagawa = L.fibers.reduce((s, f) => s * f.c, 1)
  const tors = torsion(D, p)
  const lstar = fraction(num, den)
  const shaReg = fraction(lstar[0] * q ** BigInt(chiSurface - 1) * BigInt(tors * tors),
    lstar[1] * BigInt(tamagawa))
  return { ...L, N: L.c.length - 1, rank, lstar, chi: chiSurface, tamagawa, tors, shaReg }
}

export function torsion(D, p) {
  let g = 0
  for (let m = 1; m <= 6; m++) {
    const F = field(p, m)
    const a = legendreTraces(F)
    for (let t = 2; t < F.q; t++) {
      const d = chi(F, evalPoly(F, D, t))
      if (d) g = gcdInt(g, F.q + 1 - d * a[t])
    }
    while (g && g % 2 === 0) g /= 2
    if (g === 1) return 4
  }
  throw new Error("odd torsion not ruled out")
}

const gcdInt = (a, b) => (b ? gcdInt(b, a % b) : Math.abs(a))

export function eigenangles(c, q) {
  const N = c.length - 1
  if (N < 1) return []
  const a = c.map((ck, k) => Number(ck) / q ** k)
  const z = Array.from({ length: N }, (_, k) => [Math.cos(2.3 * k + 0.4), Math.sin(2.3 * k + 0.4)])
  const val = ([x, y]) => {
    let re = 0
    let im = 0
    for (let k = N; k >= 0; k--) [re, im] = [re * x - im * y + a[k], re * y + im * x]
    return [re, im]
  }
  for (let it = 0; it < 500; it++) {
    let moved = 0
    for (let i = 0; i < N; i++) {
      const [pr, pi] = val(z[i])
      let [dr, di] = [a[N], 0]
      for (let j = 0; j < N; j++) {
        if (j === i) continue
        const [ur, ui] = [z[i][0] - z[j][0], z[i][1] - z[j][1]]
        ;[dr, di] = [dr * ur - di * ui, dr * ui + di * ur]
      }
      const s = dr * dr + di * di
      const step = [(pr * dr + pi * di) / s, (pi * dr - pr * di) / s]
      z[i] = [z[i][0] - step[0], z[i][1] - step[1]]
      moved = Math.max(moved, Math.hypot(...step))
    }
    if (moved < 1e-14) break
  }
  return z.map(([x, y]) => Math.abs(Math.atan2(-y, x))).sort((u, v) => u - v)
}

export function family(p, n) {
  return monics(p, n).filter((D) => {
    if (D.length && D[0] === 0) return false
    const at1 = D.reduce((s, x) => s + x, 0) % p
    return at1 !== 0 && squarefree(D, p)
  })
}

function squarefree(D, p) {
  const d = norm(D.slice(1).map((x, i) => x * (i + 1)), p)
  if (!d.length) return deg(D) <= 0
  let [a, b] = [D, d]
  while (b.length) [a, b] = [b, pdivmod(a, b, p)[1]]
  return deg(a) === 0
}

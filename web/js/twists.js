import { Chart } from "./chart.js"
import { bsd, eigenangles, family, order } from "./funcfield.js"

const SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹"
const sup = (k) => [...String(k)].map((c) => SUP[c]).join("")
const SUB = "₀₁₂₃₄₅₆₇₈₉"
const sub = (k) => [...String(k)].map((c) => SUB[c]).join("")
export const LIMIT = 3200

export function polyText(c, x = "t") {
  const terms = []
  for (let k = c.length - 1; k >= 0; k--) {
    const a = c[k]
    if (a === 0 || a === 0n) continue
    const neg = a < 0
    const abs = neg ? -a : a
    const coef = k && (abs === 1 || abs === 1n) ? "" : String(abs)
    const mono = k === 0 ? "" : k === 1 ? x : x + sup(k)
    terms.push([neg, coef + mono])
  }
  if (!terms.length) return "0"
  return terms
    .map(([neg, s], i) => (i === 0 ? (neg ? "−" : "") + s : (neg ? " − " : " + ") + s))
    .join("")
}

export function ascending(c, x = "T") {
  const terms = []
  c.forEach((a, k) => {
    if (a === 0n) return
    const neg = a < 0n
    const abs = neg ? -a : a
    const coef = k && abs === 1n ? "" : String(abs)
    terms.push([neg, coef + (k === 0 ? "" : k === 1 ? x : x + sup(k))])
  })
  return terms
    .map(([neg, s], i) => (i === 0 ? (neg ? "−" : "") + s : (neg ? " − " : " + ") + s))
    .join("")
}

export const frac = ([n, d]) => (d === 1n ? String(n) : `${n}/${d}`)

export function isSquare([n, d]) {
  if (d !== 1n || n < 0n) return false
  let r = BigInt(Math.round(Math.sqrt(Number(n))))
  while (r * r > n) r--
  while ((r + 1n) * (r + 1n) <= n) r++
  return r * r === n
}

export function degrees(q) {
  const out = []
  for (let n = 1; q ** (n + 1) <= LIMIT; n++) out.push(n)
  return out
}

export function twistPlots(el) {
  const aChart = new Chart(el.angles, { l: 44, r: 12, t: 14, b: 30 })
  const rChart = new Chart(el.ranks, { l: 44, r: 12, t: 14, b: 30 })
  let rows = []
  let cur = null

  function setFamily() {
    const q = Number(el.q.value)
    const ns = degrees(q)
    const keep = Number(el.n.value)
    el.n.replaceChildren(...ns.map((n) => new Option(String(n), String(n))))
    el.n.value = String(ns.includes(keep) ? keep : ns.at(-1))
    const n = Number(el.n.value)
    rows = family(q, n).map((D) => ({ D, ...bsd(D, q) }))
    el.D.replaceChildren(
      ...rows.map((r, i) => new Option(`${polyText(r.D)}   rank ${r.rank}`, String(i))),
    )
    const first = rows.findIndex((r) => r.rank === Math.max(...rows.map((s) => s.rank)))
    el.D.value = String(first)
    setTwist(first)
    drawRanks()
  }

  function setTwist(i) {
    cur = rows[i]
    if (!cur) return
    const q = BigInt(cur.q)
    const sign = cur.eps === 1 ? "+1" : "−1"
    el.info.textContent =
      `E: y² = x(x − D)(x − tD) over 𝔽${sub(cur.q)}(t),  D = ${polyText(cur.D)}\n` +
      `L(E, T) = ${ascending(cur.c)}\n` +
      `deg L = ${cur.N}   ε = ${sign}   ord at T = 1/${cur.q}: ${cur.rank}`
    el.fibers.replaceChildren(
      row("th", ["place", "fiber", "c_v"]),
      ...cur.fibers.map((f) => row("td", [f.P ? polyText(f.P) : "∞", f.kind, String(f.c)])),
    )
    const lines = [
      `χ = ${cur.chi}   τ = Π c_v = ${cur.tamagawa}   E(K)_tors = (ℤ/2)², order ${cur.tors}`,
      `L*(E) = ${frac(cur.lstar)}`,
      `|Sha| · Reg = L* q^(χ−1) |tors|² / τ = ${frac(cur.shaReg)}`,
    ]
    if (cur.rank === 0) {
      lines.push(`rank 0, so Reg = 1 and |Sha| = ${frac(cur.shaReg)}` +
        (isSquare(cur.shaReg) ? ", a square" : ", NOT a square"))
    }
    el.bsd.textContent = lines.join("\n")
    const [plus, rest] = order(cur.c, q)
    const [minus, core] = order(rest, -q)
    cur.plus = plus
    cur.minus = minus
    cur.theta = eigenangles(core, cur.q)
    drawAngles()
  }

  function row(tag, cells) {
    const tr = document.createElement("tr")
    for (const c of cells) {
      const td = document.createElement(tag)
      td.textContent = c
      tr.append(td)
    }
    return tr
  }

  function drawAngles() {
    aChart.resize()
    aChart.clear()
    if (!cur) return
    aChart.setView(0, Math.PI, 0, 1.25)
    aChart.axes({
      xTicks: [0, Math.PI / 4, Math.PI / 2, (3 * Math.PI) / 4, Math.PI],
      yTicks: [],
      xLabel: "θ",
      xFormat: (v) => ["0", "π/4", "π/2", "3π/4", "π"][Math.round((4 * v) / Math.PI)],
    })
    const { colors } = aChart
    const seen = new Map()
    for (const t of cur.theta) {
      const key = t.toFixed(9)
      const h = 1 + 0.12 * (seen.get(key) ?? 0)
      seen.set(key, (seen.get(key) ?? 0) + 1)
      aChart.line([t, t], [0, h], { color: colors.series, width: 2 })
    }
    if (cur.plus) aChart.dots([0], [0], { color: colors.accent, r: 3 + 2 * cur.plus })
    if (cur.minus) aChart.dots([Math.PI], [0], { color: colors.accent, r: 3 + 2 * cur.minus })
  }

  function drawRanks() {
    rChart.resize()
    rChart.clear()
    if (!rows.length) return
    const top = Math.max(...rows.map((r) => r.rank))
    const counts = Array.from({ length: top + 1 }, (_, k) => rows.filter((r) => r.rank === k).length)
    rChart.setView(-0.5, top + 0.5, 0, 1.12 * Math.max(...counts))
    rChart.axes({
      xTicks: counts.map((_, k) => k),
      xLabel: "rank",
      xFormat: (v) => String(Math.round(v)),
    })
    counts.forEach((c, k) => rChart.bars([k - 0.4, k + 0.4], [c], rChart.colors.series))
    const sha = new Map()
    for (const r of rows.filter((s) => s.rank === 0)) {
      const key = frac(r.shaReg)
      sha.set(key, (sha.get(key) ?? 0) + 1)
    }
    const shaText = [...sha.entries()]
      .sort((a, b) => Number(a[0]) - Number(b[0]))
      .map(([k, v]) => `${v} with |Sha| = ${k}`)
      .join(", ")
    el.readout.textContent =
      `${rows.length} twists of degree ${el.n.value}: ` +
      counts.map((c, k) => `${c} of rank ${k}`).join(", ") +
      (shaText ? `.  Rank 0: ${shaText}` : "")
  }

  el.q.addEventListener("change", setFamily)
  el.n.addEventListener("change", setFamily)
  el.D.addEventListener("change", () => setTwist(Number(el.D.value)))
  setFamily()
  return () => {
    drawAngles()
    drawRanks()
  }
}

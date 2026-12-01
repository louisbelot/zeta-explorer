import { Chart } from "./chart.js"
import { bias, explicitRace, observedRace, pdf, race } from "./race.js"

const T = 200
const SAMPLES = 1200
const LOG_LO = Math.log(100)
const PLAY_MS = 10000

const superscript = (k) => [...String(k)].map((c) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[c]).join("")
const tenPower = (v) => (Number.isInteger(v) ? `10${superscript(v)}` : "")

export function racePlots(el) {
  const chart = new Chart(el.plot, { l: 44, r: 12, t: 14, b: 30 })
  const density = new Chart(el.density, { l: 44, r: 12, t: 14, b: 30 })
  const top = Number(el.slider.max)
  let R = null
  let logs = []
  let observed = null
  let curve = null
  let K = 0
  let timer = null
  let shape = null

  function load() {
    const [q, a, b] = el.pick.value.split(",").map(Number)
    const hi = Math.log(Number(el.xmax.value))
    R = race(q, a, b, T)
    logs = Array.from({ length: SAMPLES }, (_, i) => LOG_LO + ((hi - LOG_LO) * i) / (SAMPLES - 1))
    observed = observedRace(q, a, b, logs)
    curve = null
    K = -1
    const us = Array.from({ length: 401 }, (_, i) => R.bias - 6 + (12 * i) / 400)
    shape = { us, ps: pdf(R, us), delta: bias(R) }
    el.info.textContent =
      `${R.gamma.length} zeros with |γ| < ${T} from the characters mod ${q} ` +
      `with χ(${a}) ≠ χ(${b}). ` +
      `Rubinstein-Sarnak: ${a} mod ${q} leads ${(100 * shape.delta).toFixed(3)}% of the time ` +
      `(logarithmic density); the primes up to ${el.xmax.selectedOptions[0].text} ` +
      `give ${(100 * observed.ahead).toFixed(2)}%.`
  }

  const zerosFor = (v) => Math.round((R.gamma.length * v) / top)

  function draw() {
    const want = zerosFor(Number(el.slider.value))
    if (want !== K) {
      curve = explicitRace(R, logs, want, observed.powers)
      K = want
    }
    el.count.textContent = `${K} of ${R.gamma.length} zeros`
    const xs = logs.map((L) => L / Math.LN10)
    let lo = Infinity
    let hi = -Infinity
    for (const v of observed.values) {
      lo = Math.min(lo, v)
      hi = Math.max(hi, v)
    }
    const pad = 0.15 * (hi - lo)
    chart.resize()
    chart.setView(xs[0], xs.at(-1), lo - pad, hi + pad)
    chart.clear()
    chart.axes({ xLabel: "x", yLabel: "φ(q)(θ(x; a) − θ(x; b))/√x", xFormat: tenPower })
    chart.line([xs[0], xs.at(-1)], [0, 0], { color: chart.colors.muted, width: 1 })
    chart.line(xs, observed.powers, { color: chart.colors.accent, width: 1.2, dash: [5, 4] })
    chart.line(xs, observed.values, { color: chart.colors.ink, width: 1.1 })
    chart.line(xs, curve, { color: chart.colors.series, width: 1.4 })

    const { us, ps, delta } = shape
    const peak = Math.max(...ps)
    density.resize()
    density.setView(us[0], us.at(-1), 0, 1.15 * peak)
    density.clear()
    density.axes({ xLabel: "limit value", yLabel: "density" })
    const w = us[1] - us[0]
    const edges = [...us.map((u) => u - w / 2), us.at(-1) + w / 2]
    density.bars(edges, ps.map((p, i) => (us[i] > 0 ? p : 0)), density.colors.soft)
    density.line(us, ps, { color: density.colors.series, width: 1.5 })
    density.line([0, 0], [0, 1.15 * peak], { color: density.colors.ink, width: 1 })
    density.line([R.bias, R.bias], [0, 1.15 * peak], {
      color: density.colors.accent, width: 1, dash: [5, 4],
    })
    el.readout.textContent = `shaded: P(lead) = ${delta.toFixed(6)}, mean ${R.bias}`
  }

  function stop() {
    cancelAnimationFrame(timer)
    timer = null
    el.play.textContent = "play"
  }

  el.play.addEventListener("click", () => {
    if (timer !== null) return stop()
    if (Number(el.slider.value) >= top) el.slider.value = 0
    const start = performance.now() - (Number(el.slider.value) / top) * PLAY_MS
    el.play.textContent = "pause"
    const tick = (now) => {
      el.slider.value = Math.min(top, Math.round(((now - start) / PLAY_MS) * top))
      draw()
      if (Number(el.slider.value) >= top) stop()
      else timer = requestAnimationFrame(tick)
    }
    timer = requestAnimationFrame(tick)
  })
  el.slider.addEventListener("input", () => {
    stop()
    draw()
  })
  for (const control of [el.pick, el.xmax]) {
    control.addEventListener("change", () => {
      stop()
      load()
      draw()
    })
  }

  load()
  return draw
}

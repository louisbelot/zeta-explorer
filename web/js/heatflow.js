import { Chart } from "./chart.js"
import { contour, htLine, newton, realZeros } from "./heat.js"

const LO = 1119
const HI = 1139
const SAMPLES = 500
const T_C = -0.0614041
const X_C = 1128.71107
const PLAY_MS = 8000

export function heatPlot(el) {
  const chart = new Chart(el.plot, { l: 44, r: 12, t: 14, b: 30 })
  const lo = Number(el.slider.min)
  const hi = Number(el.slider.max)
  const xs = Array.from({ length: SAMPLES }, (_, i) => LO + ((HI - LO) * i) / (SAMPLES - 1))
  const cache = new Map()
  let timer = null

  function frame(t) {
    const key = t.toFixed(4)
    if (!cache.has(key)) {
      const c = contour(t, HI + 1)
      const ys = xs.map((x) => htLine(c, x))
      const zeros = realZeros(c, LO, HI)
      let pair = null
      if (t < T_C) pair = newton(X_C, Math.sqrt(2 * (T_C - t)), c)
      cache.set(key, { ys, zeros, pair })
    }
    return cache.get(key)
  }

  function draw() {
    const t = Number(el.slider.value)
    const { ys, zeros, pair } = frame(t)
    let m = 0
    for (const y of ys) m = Math.max(m, Math.abs(y))
    chart.resize()
    chart.setView(LO, HI, -1.15 * m, 1.15 * m)
    chart.clear()
    chart.axes({ xLabel: "x", yLabel: "H_t(x) e^(πx/8)" })
    chart.line([LO, HI], [0, 0], { color: chart.colors.muted, width: 1 })
    chart.line(xs, ys, { color: chart.colors.series, width: 1.5 })
    chart.dots(zeros, zeros.map(() => 0), { color: chart.colors.ink, r: 3 })
    if (pair) chart.dots([pair[0]], [0], { color: chart.colors.accent, r: 4 })
    let text = `t = ${t.toFixed(4)}: ${zeros.length} real zeros in [${LO}, ${HI}]`
    if (pair) {
      const [x, y] = pair
      text += `; the pair has left the line at ${x.toFixed(4)} ± ${Math.abs(y).toFixed(4)}i`
    } else {
      const near = zeros.filter((x) => Math.abs(x - X_C) < 0.5)
      if (near.length === 2) {
        const g = near[1] - near[0]
        const model = 8 * (t - T_C)
        text += `; gap² of the pair ${(g * g).toFixed(4)}, 8(t − t_c) = ${model.toFixed(4)}`
      }
    }
    el.readout.textContent = text
  }

  function stop() {
    cancelAnimationFrame(timer)
    timer = null
    el.play.textContent = "play"
  }

  el.play.addEventListener("click", () => {
    if (timer !== null) return stop()
    if (Number(el.slider.value) <= lo) el.slider.value = hi
    const start = performance.now() - ((hi - Number(el.slider.value)) / (hi - lo)) * PLAY_MS
    el.play.textContent = "pause"
    const tick = (now) => {
      const t = Math.max(lo, hi - ((now - start) / PLAY_MS) * (hi - lo))
      el.slider.value = Math.round(t / Number(el.slider.step)) * Number(el.slider.step)
      draw()
      if (Number(el.slider.value) <= lo) stop()
      else timer = requestAnimationFrame(tick)
    }
    timer = requestAnimationFrame(tick)
  })
  el.slider.addEventListener("input", () => {
    stop()
    draw()
  })

  return draw
}

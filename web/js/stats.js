import { Chart } from "./chart.js"

export function statsPlots(spacingCanvas, pairCanvas, residualCanvas, gapsCanvas, intro, data) {
  const [m, e] = data.t0.toExponential(2).split("e+")
  const t0 = `${m}·10${[...e].map((c) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[c]).join("")}`
  intro.textContent +=
    ` The ${data.count.toLocaleString("en-US")} zeros below start at n = 10¹² (t ≈ ${t0}).` +
    ` Their spacings sit ${data.ks.toFixed(4)} from the GUE law in Kolmogorov-Smirnov distance.`

  const spacing = new Chart(spacingCanvas, { l: 40, r: 10, t: 12, b: 30 })
  const pair = new Chart(pairCanvas, { l: 40, r: 10, t: 12, b: 30 })
  const residual = new Chart(residualCanvas, { l: 52, r: 10, t: 12, b: 30 })
  const gaps = new Chart(gapsCanvas, { l: 52, r: 10, t: 12, b: 30 })

  return () => {
    const sp = data.spacing
    spacing.resize()
    spacing.setView(0, sp.s.at(-1), 0, 1.15)
    spacing.clear()
    spacing.axes({ xLabel: "s", yLabel: "density" })
    spacing.bars(sp.edges, sp.density, spacing.colors.soft)
    spacing.line(sp.s, sp.poisson, { color: spacing.colors.muted, width: 1.4, dash: [2, 3] })
    spacing.line(sp.s, sp.wigner, { color: spacing.colors.muted, width: 1.4, dash: [6, 4] })
    spacing.line(sp.s, sp.gue, { color: spacing.colors.series, width: 2 })

    const pc = data.pair
    pair.resize()
    pair.setView(0, pc.uu.at(-1), 0, 1.3)
    pair.clear()
    pair.axes({ xLabel: "u", yLabel: "R₂(u)" })
    pair.line(pc.uu, pc.montgomery, { color: pair.colors.series, width: 2 })
    pair.line(pc.uu, pc.bk, { color: pair.colors.accent, width: 1.6 })
    pair.dots(pc.u, pc.r, { color: pair.colors.ink, r: 2.4 })

    const rs = data.residual
    const lo = Math.min(...rs.r.map((r, i) => r - rs.err[i]), ...rs.bk)
    const hi = Math.max(...rs.r.map((r, i) => r + rs.err[i]), ...rs.bk)
    const pad = (hi - lo) * 0.08
    residual.resize()
    residual.setView(0, rs.uu.at(-1), lo - pad, hi + pad)
    residual.clear()
    residual.axes({ xLabel: "u", yLabel: "R₂ − Montgomery" })
    residual.line([0, rs.uu.at(-1)], [0, 0], { color: residual.colors.series, width: 2 })
    residual.line(rs.uu, rs.bk, { color: residual.colors.accent, width: 2 })
    rs.u.forEach((u, i) => {
      const [r, e] = [rs.r[i], rs.err[i]]
      residual.line([u, u], [r - e, r + e], { color: residual.colors.muted, width: 1 })
    })
    residual.dots(rs.u, rs.r, { color: residual.colors.ink, r: 2.4 })

    const gp = data.gaps
    const glo = Math.min(...gp.r.map((r, i) => r - gp.err[i]), ...gp.cue, ...gp.kernel)
    const ghi = Math.max(...gp.r.map((r, i) => r + gp.err[i]), ...gp.cue, ...gp.kernel)
    const gpad = (ghi - glo) * 0.08
    gaps.resize()
    gaps.setView(0, gp.sg.at(-1), glo - gpad, ghi + gpad)
    gaps.clear()
    gaps.axes({ xLabel: "s", yLabel: "p(s) − p_GUE(s)" })
    gaps.line([0, gp.sg.at(-1)], [0, 0], { color: gaps.colors.series, width: 2 })
    gaps.line(gp.sg, gp.cue, { color: gaps.colors.muted, width: 1.6, dash: [6, 4] })
    gaps.line(gp.sg, gp.kernel, { color: gaps.colors.accent, width: 2 })
    gp.s.forEach((s, i) => {
      const [r, e] = [gp.r[i], gp.err[i]]
      gaps.line([s, s], [r - e, r + e], { color: gaps.colors.muted, width: 1 })
    })
    gaps.dots(gp.s, gp.r, { color: gaps.colors.ink, r: 2.2 })
  }
}

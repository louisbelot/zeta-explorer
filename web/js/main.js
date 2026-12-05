import { curvePlots } from "./curves.js"
import { dirichletPlots } from "./dirichlet.js"
import { domainPlot } from "./domain.js"
import { zExplorer } from "./explorer.js"
import { heatPlot } from "./heatflow.js"
import { primesPlot } from "./primes.js"
import { racePlots } from "./races.js"
import { statsPlots } from "./stats.js"
import { twistPlots } from "./twists.js"
import { zFunction } from "./zeta.js"

const $ = (id) => document.getElementById(id)
const load = (name) => fetch(new URL(`../data/${name}`, import.meta.url)).then((r) => r.json())

const [rs, zeros, spacing] = await Promise.all(["rs.json", "zeros.json", "spacing.json"].map(load))

const redraw = [
  domainPlot($("domain-img"), $("domain-overlay"), $("domain-readout"), $("domain-reset")),
  zExplorer($("z-plot"), zFunction(rs), zeros.gamma, $("z-readout"), $("zeros")),
  primesPlot($("psi-plot"), zeros.gamma, {
    slider: $("psi-k"),
    count: $("psi-count"),
    play: $("psi-play"),
    xmax: $("psi-x"),
  }),
  heatPlot({
    plot: $("heat-plot"),
    slider: $("heat-t"),
    play: $("heat-play"),
    readout: $("heat-readout"),
  }),
  dirichletPlots({
    section: $("dirichlet"),
    q: $("l-q"),
    select: $("l-chi"),
    info: $("l-info"),
    plot: $("l-plot"),
    readout: $("l-readout"),
    rows: $("l-rows"),
    rowsReadout: $("l-rows-readout"),
  }),
  racePlots({
    pick: $("race-pick"),
    xmax: $("race-x"),
    info: $("race-info"),
    plot: $("race-plot"),
    density: $("race-density"),
    slider: $("race-k"),
    play: $("race-play"),
    count: $("race-count"),
    readout: $("race-readout"),
  }),
  curvePlots({
    section: $("elliptic"),
    a: $("ec-a"),
    d: $("ec-d"),
    info: $("ec-info"),
    plot: $("ec-plot"),
    readout: $("ec-readout"),
    twists: $("ec-twists"),
    twistsReadout: $("ec-twists-readout"),
  }),
  twistPlots({
    q: $("ff-q"),
    n: $("ff-n"),
    D: $("ff-D"),
    info: $("ff-info"),
    angles: $("ff-angles"),
    fibers: $("ff-fibers"),
    bsd: $("ff-bsd"),
    ranks: $("ff-ranks"),
    readout: $("ff-readout"),
  }),
  statsPlots($("spacing-plot"), $("pair-plot"), $("residual-plot"), $("gaps-plot"), $("stats-intro"), spacing),
]

const all = () => redraw.forEach((f) => f())
new ResizeObserver(all).observe(document.querySelector("main"))
matchMedia("(prefers-color-scheme: dark)").addEventListener("change", all)

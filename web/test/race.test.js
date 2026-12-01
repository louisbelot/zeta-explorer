import assert from "node:assert/strict"
import { test } from "node:test"

import { conrey } from "../js/characters.js"
import {
  besselJ0,
  bias,
  explicitRace,
  inducing,
  observedRace,
  pdf,
  race,
  squareRoots,
  totient,
} from "../js/race.js"

const close = (got, want, tol, what) =>
  assert.ok(Math.abs(got - want) <= tol, `${what}: got ${got}, want ${want}`)

test("square roots and totient", () => {
  assert.equal(squareRoots(8, 1), 4)
  assert.equal(squareRoots(8, 3), 0)
  assert.equal(squareRoots(5, 4), 2)
  assert.equal(totient(12), 4)
})

test("chi mod 12 of conductor 4 is induced by chi_4", () => {
  const psi = inducing(conrey(12, 7))
  assert.equal(psi.q, 4)
  assert.equal(psi.n, 3)
})

test("J0 matches known values", () => {
  close(besselJ0(1), 0.7651976865579666, 1e-15, "J0(1)")
  close(besselJ0(2.404825557695773), 0, 1e-15, "first zero")
  close(besselJ0(-30), -0.08636798358104, 1e-13, "J0(-30)")
})

const races = new Map()
const get = (q, a, b) => {
  const key = `${q}:${a}:${b}`
  if (!races.has(key)) races.set(key, race(q, a, b, 200))
  return races.get(key)
}

test("densities match Fiorilli and Martin", () => {
  for (const [q, a, ref] of [
    [3, 2, 0.999063], [4, 3, 0.995928], [5, 2, 0.952175], [8, 3, 0.999569],
    [12, 11, 0.999977],
  ]) {
    close(bias(get(q, a, 1)), ref, 2e-5, `delta(${q}; ${a}, 1)`)
  }
})

test("swapping the race flips the density", () => {
  close(bias(get(5, 2, 1)) + bias(race(5, 1, 2, 200)), 1, 1e-12, "delta + delta'")
})

test("pdf integrates to one and to the density above zero", () => {
  const R = get(4, 3, 1)
  const h = 0.01
  const us = Array.from({ length: 2400 }, (_, i) => -10 + (i + 0.5) * h)
  const p = pdf(R, us)
  close(p.reduce((s, v) => s + v, 0) * h, 1, 1e-6, "total")
  close(p.reduce((s, v, i) => s + (us[i] > 0 ? v : 0), 0) * h, bias(R), 1e-5, "positive part")
})

test("the explicit formula tracks the mod 4 race", () => {
  const R = get(4, 3, 1)
  const step = Math.log(1e5 / 300) / 399
  const logs = Array.from({ length: 400 }, (_, i) => Math.log(300) + i * step)
  const { values, powers } = observedRace(4, 3, 1, logs)
  const approx = explicitRace(R, logs, R.gamma.length, powers)
  const err = values.map((v, i) => v - approx[i])
  const mean = err.reduce((s, v) => s + v, 0) / err.length
  const abs = err.reduce((s, v) => s + Math.abs(v), 0) / err.length
  assert.ok(Math.abs(mean) < 0.05 && abs < 0.2, `mean ${mean}, mean abs ${abs}`)
  const late = logs.map((L, i) => i).filter((i) => logs[i] > Math.log(3e4))
  assert.ok(late.every((i) => Math.abs(powers[i] - R.bias) < 0.25))
})

test("lead shares up to a million", () => {
  const logs = [Math.log(1e6)]
  close(observedRace(3, 2, 1, logs).ahead, 1, 1e-12, "share of log x")
  close(observedRace(4, 3, 1, logs).ahead, 0.9302788233322836, 1e-12, "mod 4, as in bias.py")
  close(observedRace(12, 11, 1, logs).ahead, 0.8083785805159528, 1e-12, "mod 12, as in bias.py")
})

test("residues must be distinct units", () => {
  assert.throws(() => race(4, 1, 1, 10), RangeError)
  assert.throws(() => race(6, 2, 1, 10), RangeError)
})

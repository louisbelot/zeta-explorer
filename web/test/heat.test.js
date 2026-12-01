import assert from "node:assert/strict"
import { test } from "node:test"

import { contour, ht, htLine, newton, realZeros } from "../js/heat.js"

const rel = (got, want, tol, what) =>
  assert.ok(Math.abs(got - want) <= tol * Math.abs(want), `${what}: got ${got}, want ${want}`)

const scale = (x) => Math.exp((Math.PI / 8) * x)

test("H_t matches heat.py", () => {
  for (const [x, t, v, dv] of [
    [28, 0, 2.5161805529407258e-5, -1.0056054066188263e-4],
    [100, 0, 3.9527439074473914e-16, 7.66436687651807e-16],
    [1128.5, 0, -2.98531177550843e-190, -9.96207780035298e-190],
    [1128.71, -0.05, -6.512416511556057e-191, 6.435500831731302e-191],
    [1125, 0.1, 5.585942425794198e-190, 4.557198536798282e-188],
    [1130, -0.1, 2.367813488944811e-189, 2.002954278374035e-189],
  ]) {
    const c = contour(t, x)
    rel(ht(x, 0, c, 0, true)[0], v * scale(x), 1e-9, `H_${t}(${x})`)
    rel(ht(x, 0, c, 1, true)[0], dv * scale(x), 1e-9, `H'_${t}(${x})`)
    rel(ht(x, 0, c)[0], v, 1e-9, `unscaled H_${t}(${x})`)
  }
})

test("the real-line sum equals the general one", () => {
  const c = contour(-0.04, 1140)
  for (const x of [1119.3, 1128.7, -1131.9]) {
    rel(htLine(c, x), ht(x, 0, c, 0, true)[0], 1e-12, `x = ${x}`)
  }
})

test("H_0 off the line matches heat.py", () => {
  const [re, im] = ht(600, 3, contour(0, 603), 0, true)
  rel(re, 2.9406908491862177e-98 * scale(600), 1e-9, "Re")
  rel(im, -3.045137604235403e-99 * scale(600), 1e-9, "Im")
})

test("H_0 is even and its derivative odd", () => {
  const c = contour(0, 50)
  rel(ht(-42, 0, c)[0], ht(42, 0, c)[0], 1e-14, "H(-x)")
  rel(ht(-42, 0, c, 1)[0], -ht(42, 0, c, 1)[0], 1e-14, "H'(-x)")
})

test("zeros of H_0 are twice the zeros of zeta", () => {
  const z = realZeros(contour(0, 1140), 1119, 1139)
  const want = [1120.48161499, 1125.11841523, 1128.32175822, 1129.01211188, 1133.39757537,
    1135.4635158, 1137.84791036]
  assert.equal(z.length, want.length)
  z.forEach((x, i) => assert.ok(Math.abs(x - want[i]) < 1e-7, `zero ${i}: ${x}`))
  assert.ok(Math.abs(realZeros(contour(0, 30), 27, 30)[0] - 2 * 14.134725141734693) < 1e-9)
})

test("the close pair collides between t = -0.06 and -0.07", () => {
  const near = realZeros(contour(-0.06, 1132), 1125, 1132)
  assert.equal(near.length, 3)
  assert.ok(Math.abs(near[1] - 1128.65708639) < 1e-7 && Math.abs(near[2] - 1128.76303491) < 1e-7)
  const c = contour(-0.07, 1132)
  assert.equal(realZeros(c, 1127, 1130).length, 0)
  const [x, y] = newton(1128.71, 0.02, c)
  assert.ok(Math.abs(x - 1128.7172144815243) < 1e-8 && Math.abs(y - 0.1313967130674498) < 1e-8)
})

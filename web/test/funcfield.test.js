import assert from "node:assert/strict"
import { readFileSync } from "node:fs"
import { test } from "node:test"

import {
  add,
  bsd,
  chi,
  eigenangles,
  evalPoly,
  family,
  field,
  mul,
  order,
  primes,
} from "../js/funcfield.js"

const ref = JSON.parse(readFileSync(new URL("./reference.json", import.meta.url)))

test("field tables are a field", () => {
  for (const [p, m] of [[3, 1], [3, 4], [5, 2], [7, 3], [13, 2]]) {
    const F = field(p, m)
    for (let a = 1; a < F.q; a += 7) {
      for (let b = 0; b < F.q; b += 5) {
        assert.equal(mul(F, a, add(F, b, 1)), add(F, mul(F, a, b), a))
      }
    }
    let squares = 0
    for (let a = 1; a < F.q; a++) squares += chi(F, a) === 1
    assert.equal(squares, (F.q - 1) / 2)
  }
})

test("evaluation agrees with integer arithmetic over F_p", () => {
  const F = field(7, 1)
  for (let t = 0; t < 7; t++) assert.equal(evalPoly(F, [3, 0, 5, 1], t), (3 + 5 * t * t + t ** 3) % 7)
})

test("factorization into monic primes", () => {
  assert.deepEqual(primes([2, 0, 2, 1], 3), [[1, 1], [2, 1, 1]])
  assert.deepEqual(primes([2, 0, 0, 1], 3), [[2, 1]])
  assert.deepEqual(primes([1, 0, 1], 3), [[1, 0, 1]])
  assert.deepEqual(primes([0, 6, 7, 1], 13), [[0, 1], [1, 1], [6, 1]])
})

test("L-polynomials, fibers and BSD match the python version", () => {
  for (const r of ref.funcfield) {
    const b = bsd(r.D, r.q)
    const what = `q = ${r.q}, D = ${r.D}`
    assert.deepEqual(b.c.map(String), r.c, what)
    assert.equal(b.eps, r.eps, what)
    assert.equal(b.rank, r.rank, what)
    assert.equal(b.chi, r.chi, what)
    assert.deepEqual(b.fibers.map((f) => [f.P, f.kind, f.c]), r.fibers, what)
    assert.deepEqual(b.shaReg.map(Number), r.shaReg, what)
  }
})

test("eigenangles match numpy's roots", () => {
  for (const r of ref.funcfield) {
    const q = BigInt(r.q)
    const b = bsd(r.D, r.q)
    const core = order(order(b.c, q)[1], -q)[1]
    const got = eigenangles(core, r.q)
    assert.equal(got.length, r.angles.length)
    got.forEach((x, i) => assert.ok(Math.abs(x - r.angles[i]) < 1e-9, `${r.D}: ${x} vs ${r.angles[i]}`))
  }
})

test("rank counts over whole families", () => {
  for (const [q, n, counts] of ref.ffranks) {
    const got = [0, 0, 0, 0]
    for (const D of family(q, n)) got[bsd(D, q).rank]++
    assert.deepEqual(got, counts, `q = ${q}, deg ${n}`)
  }
})

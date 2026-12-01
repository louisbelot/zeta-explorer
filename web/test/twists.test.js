import assert from "node:assert/strict"
import { test } from "node:test"

import { bsd, family } from "../js/funcfield.js"
import { ascending, degrees, isSquare, polyText } from "../js/twists.js"

test("rank 0 gives a square Sha", () => {
  for (const D of family(5, 3)) {
    const b = bsd(D, 5)
    if (b.rank === 0) assert.ok(isSquare(b.shaReg), `${D}`)
  }
})

test("formatting", () => {
  assert.equal(polyText([2, 0, 1, 1]), "t³ + t² + 2")
  assert.equal(polyText([0, 1]), "t")
  assert.equal(ascending([1n, -2n, 0n, 18n, -81n]), "1 − 2T + 18T³ − 81T⁴")
  assert.deepEqual(degrees(5), [1, 2, 3, 4])
  assert.deepEqual(degrees(13), [1, 2])
  assert.ok(isSquare([36n, 1n]) && !isSquare([5n, 2n]) && !isSquare([8n, 1n]))
})

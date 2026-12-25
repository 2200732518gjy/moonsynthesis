///|
test "Hedges g applies finite sample correction and symmetric variance" {
  let a : Arm = { n: 20, mean: 3.0, sd: 2.0, }
  let b : Arm = { n: 20, mean: 1.0, sd: 2.0, }
  let x = hedges_g("g", a, b)
  let j = 1.0 - 3.0 / 151.0
  assert_true((x.effect - j).abs() < 1.0e-12)
  assert_true((x.variance - (0.1 + j * j / (2.0 * 36.06))).abs() < 1.0e-12)
  let y = hedges_g("r", b, a)
  assert_eq(y.effect, -x.effect)
  assert_eq(y.variance, x.variance)
  let bad = try {
    ignore(
      hedges_g("bad", { n: 2, mean: 1.0, sd: 0.0, }, {
        n: 2,
        mean: 2.0,
        sd: 0.0,
      }),
    )
    false
  } catch {
    _ => true
  }
  assert_true(bad)
}

///|
test "standardization is unit invariant even if SD squared is unrepresentable" {
  let j = 1.0 - 3.0 / 71.0
  for s in [2.0e-162, 1.0e-180, 1.0, 1.0e154, 1.0e308] {
    let a : Arm = { n: 10, mean: s, sd: s, }
    for m in [0.0, -s] {
      let b : Arm = { n: 10, mean: m, sd: s, }
      let expected = if m == 0.0 { j } else { 2.0 * j }
      let g = hedges_g("a", a, b)
      assert_true((g.effect - expected).abs() < 1.0e-14)
      assert_true(
        (g.variance - 0.2 - expected * expected / 32.12).abs() < 1.0e-14,
      )
      assert_eq(hedges_g("b", b, a).effect, -g.effect)
    }
  }
  let rejected = try {
    ignore(
      hedges_g("lost", { n: 3, mean: 1.0e-200, sd: 1.0e200, }, {
        n: 3,
        mean: 0.0,
        sd: 1.0e200,
      }),
    )
    false
  } catch {
    _ => true
  }
  assert_true(rejected)
}

///|
test "normal and student reference quantiles" {
  assert_true((normal_critical(0.05) - 1.959963984540054).abs() < 2.0e-6)
  assert_true((student_critical(0.05, 1) - 12.706204736).abs() < 1.0e-7)
  assert_true((student_critical(0.05, 10) - 2.228138852).abs() < 1.0e-8)
  assert_true((student_critical(0.01, 30) - 2.749995654).abs() < 1.0e-8)
}

///|
test "probability domain validation" {
  for x in [0.0, -0.1, 0.9, 0.0 / 0.0] {
    assert_true(
      try {
        ignore(normal_critical(x))
        false
      } catch {
        _ => true
      },
    )
  }
  assert_true(
    try {
      ignore(student_critical(0.05, 0))
      false
    } catch {
      _ => true
    },
  )
}

///|
test "two-sided normal quantiles agree with SciPy at both supported endpoints" {
  // scipy.stats.norm.isf(alpha / 2); reject a loss of accuracy at the tail.
  assert_true((normal_critical(0.0001) - 3.890591886413094).abs() < 2.0e-11)
  assert_true((normal_critical(0.5) - 0.6744897501960817).abs() < 2.0e-11)
  let mut previous = normal_critical(0.0001)
  for i in 1..<101 {
    let current = normal_critical(i.to_double() / 200.0)
    assert_true(current < previous)
    previous = current
  }
}

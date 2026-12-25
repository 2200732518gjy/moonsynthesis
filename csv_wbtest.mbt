///|
test "CSV labels escape quotes newlines and formula prefixes" {
  let s = [
    study(" =SUM(1,2)", 1.0, 1.0, group="x\"y"),
    study("line\nbreak", 2.0, 1.0),
  ]
  let csv = render_csv(s)
  assert_true(csv.contains("\"' =SUM(1,2)\""))
  assert_true(csv.contains("\"x\"\"y\""))
  assert_true(csv.contains("\"line\nbreak\""))
  assert_true(csv.contains("\r\n\"pooled\""))
  assert_eq(csv_text("-cmd"), "\"'-cmd\"")
  assert_eq(csv_number(-2.0), "\"-2\"")
}

///|
test "guard spreadsheet operators following Unicode whitespace without changing other cells" {
  for space in ["　", " ", "\u2003", " \uFEFF\t"] {
    for op in ["=", "+", "-", "@"] {
      let field = space + op + "tag"
      assert_eq(csv_text(field), "\"'" + field + "\"")
      assert_eq(csv_text("'" + field), "\"''" + field + "\"")
    }
    assert_eq(csv_text(space + "tag"), "\"" + space + "tag\"")
  }
}

///|
test "forest escapes hostile text and rejects forbidden XML controls" {
  let s = [study("<script>&\"'", -1.0, 1.0), study("safe", 2.0, 1.0)]
  let svg = render_forest(s, title="<Title>")
  assert_true(svg.contains("&lt;script&gt;&amp;&quot;&apos;"))
  assert_true(!svg.contains("<script>"))
  assert_true(svg.has_prefix("<svg xmlns="))
  assert_true(svg.has_suffix("</svg>"))
  let bad = try {
    ignore(render_forest(s, title="bad\u0001"))
    false
  } catch {
    _ => true
  }
  assert_true(bad)
}

///|
test "XML text preserves CR, LF and literal character references" {
  let rows = [study("a\rb", 1.0, 1.0), study("a\nb", 2.0, 1.0)]
  let svg = render_forest(rows, title="x\r\ny&#13;")
  assert_false(svg.contains("\r"))
  assert_true(svg.contains("<title>x&#13;\ny&amp;#13;</title>"))
  assert_true(svg.contains("<title>a&#13;b / "))
  assert_true(svg.contains("<title>a\nb / "))
}

///|
test "forest isolates wide labels and keeps original IDs in row titles" {
  let wide = "华东地区儿童营养干预多中心随机对照研究二十六期"
  let rows = [
    study(wide, -2.0, 1.0),
    study("WWWWWWWWWWWWWWWWWWWWWWWW", 1.0, 1.0),
    study("短标题", 1.0, 1.0),
  ]
  let svg = render_forest(rows)
  assert_true(svg.contains("<title>" + wide + " / "))
  assert_true(svg.contains(">1. Study 1</text>"))
  assert_true(svg.contains(">2. Study 2</text>"))
  assert_true(svg.contains(">3. 短标题</text>"))
  assert_true(svg.contains("overflow=\"hidden\""))
}

///|
test "forest marks a shortened chart title and preserves its full text" {
  let part = "WWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW"
  let title = part + part + part + part
  let svg = render_forest([study("a", -2.0, 1.0), study("b", 1.0, 1.0)], title~)
  assert_true(svg.contains("<title>" + title + "</title>"))
  assert_true(svg.contains("…</text>"))
}

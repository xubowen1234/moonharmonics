///|
fn fit_frame() -> Array[Direction] {
  [
    Direction::from_cartesian(1.0, 0.0, 0.0).unwrap(),
    Direction::from_cartesian(-1.0, 0.0, 0.0).unwrap(),
    Direction::from_cartesian(0.0, 1.0, 0.0).unwrap(),
    Direction::from_cartesian(0.0, 0.0, 1.0).unwrap(),
  ]
}

///|
test "fit range depends on the restored DC rather than the centered DC" {
  for sign in [-1.0, 1.0] {
    for scatter in [false, true] {
      let ds = fit_frame()
      let ys = [4.8e307, 4.8e307, 4.8e307, -1.0e307]
      let ws = [1.0, 1.0, 1.0, 512.0]
      if scatter {
        ds.push(ds[3])
        ys[3] = -1.1e307
        ys.push(-0.9e307)
        ws[3] = 256.0
        ws.push(256.0)
      }
      let result = fit_weighted(1, ds, ys.map(v => sign * v), ws).unwrap()
      assert_eq(result.rank(), 4)
      let f = result.spectrum()
      assert_true((f.mean() / 4.8e307 - sign).abs() < 1.0e-13)
      let slope = f.coefficient(1, 0).unwrap() / 5.8e307
      assert_true(
        (slope + sign * (4.0 * @math.PI / 3.0).sqrt()).abs() < 1.0e-13,
      )
      let rms = if scatter { (512.0 / 515.0).sqrt() } else { 0.0 }
      assert_true((result.weighted_rms() / 1.0e306 - rms).abs() < 1.0e-12)
    }
  }
}

///|
test "a cancelled pair must not suppress weighting of a tiny singleton" {
  let dirs = fit_frame()
  for large in [1.0e202, 0x1.0p1023] {
    for value in [-0x1.0p-1074, 0x1.0p-1074, 0x1.8p-1073] {
      for n in [1, 2, 16] {
        let ds = [dirs[0], dirs[0], dirs[1], dirs[2]]
        let ys = [large, -large, 0.0, 0.0]
        let ws = [16.0, 16.0, 1.0, 1.0]
        for _ in 0..<n {
          ds.push(dirs[3])
          ys.push(value)
          ws.push(1.0 / n.to_double())
        }
        let result = fit_weighted(1, ds, ys, ws).unwrap()
        assert_eq(result.rank(), 4)
        assert_eq(
          result.spectrum().coefficient(1, 0).unwrap(),
          value * (4.0 * @math.PI / 3.0).sqrt(),
        )
        assert_true(
          (result.weighted_rms() / large - (32.0 / 35.0).sqrt()).abs() < 1.0e-13,
        )
      }
    }
  }
}

///|
test "a single out-of-range prediction need not overflow the fit statistics" {
  let frame = fit_frame()
  let ds = [
    frame[0],
    frame[2],
    frame[3],
    Direction::from_cartesian(-1.0, -1.0, -1.0).unwrap(),
    Direction::from_cartesian(1.0, 1.0, 1.0).unwrap(),
  ]
  // The symmetric least-squares field is a+b*(x+y+z). Solve the 2x2
  // normal equations [5,3;3,9] independently in units of 1e308.
  let r = 3.0 * 1.32 + 0.75
  let s = 3.0 * 1.32 + 2.75 * 3.0.sqrt()
  let a = (9.0 * r - 3.0 * s) / 36.0
  let b = (5.0 * s - 3.0 * r) / 36.0
  let e1 = a + b - 1.32
  let e2 = a - 3.0.sqrt() * b + 1.0
  let e3 = a + 3.0.sqrt() * b - 1.75
  let rms = ((3.0 * e1 * e1 + e2 * e2 + e3 * e3) / 5.0).sqrt()
  let result = fit_weighted(
    1,
    ds,
    [1.32e308, 1.32e308, 1.32e308, -1.0e308, 1.75e308],
    Array::make(5, 1.0),
  ).unwrap()
  assert_true((result.weighted_rms() / 1.0e308 - rms).abs() < 1.0e-13)
  assert_true((result.spectrum().mean() / 1.0e308 - a).abs() < 1.0e-13)
  for m in [-1, 0, 1] {
    let sign = if m == 0 { 1.0 } else { -1.0 }
    assert_true(
      (result.spectrum().coefficient(1, m).unwrap() / 1.0e308 -
      sign * b * (4.0 * @math.PI / 3.0).sqrt()).abs() <
      1.0e-13,
    )
  }
  assert_true(result.spectrum().evaluate(ds[4]) is Err(_))
}

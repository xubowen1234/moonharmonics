///|
fn regression_axes() -> Array[Direction] {
  let half = @math.PI / 2.0
  [
    Direction::new(0.0, 0.0).unwrap(),
    Direction::new(@math.PI, 0.0).unwrap(),
    Direction::new(half, 0.0).unwrap(),
    Direction::new(half, half).unwrap(),
    Direction::new(half, @math.PI).unwrap(),
    Direction::new(half, 3.0 * half).unwrap(),
  ]
}

///|
test "rank at minimum tolerance distinguishes a latitude from a perturbed one" {
  let n = 4096
  let ds : Array[Direction] = []
  let ys : Array[Double] = []
  for j in 0..<n {
    let phi = 2.0 * @math.PI * j.to_double() / n.to_double()
    ds.push(Direction::new(1.0, phi).unwrap())
    ys.push(2.0 + @math.sin(phi))
  }
  let ws = Array::make(n, 1.0)
  match fit_weighted(1, ds, ys, ws, rank_tolerance=1.0e-15) {
    Err(SingularSystem(3)) => ()
    _ => fail("Y10 is proportional to Y00 on a latitude")
  }
  ds[0] = Direction::new(1.01, 0.0).unwrap()
  assert_eq(
    fit_weighted(1, ds, ys, ws, rank_tolerance=1.0e-15).unwrap().rank(),
    4,
  )
}

///|
test "tiny positive weights contribute the same signal at every row position" {
  for w in [1.0e-12, 1.0e-24, 1.0e-36, 1.0e-60, 1.0e-100] {
    for k in 0..<7 {
      let ds = regression_axes()
      let ys = Array::make(6, 0.0)
      let ws = Array::make(6, 1.0)
      ds.insert(k, ds[0])
      ys.insert(k, 1.0 / w)
      ws.insert(k, w)
      // Minimize 6A^2 + 2B^2 + w(A+B-1/w)^2 for f = A + B*z.
      let a = 1.0 / (6.0 + 4.0 * w)
      let fit = fit_weighted(1, ds, ys, ws).unwrap()
      let coeff = fit.spectrum().values()
      close(coeff[0], a * (4.0 * @math.PI).sqrt(), 1.0e-13)
      close(coeff[2], a * (12.0 * @math.PI).sqrt(), 1.0e-13)
      close(coeff[1], 0.0, 1.0e-13)
      close(coeff[3], 0.0, 1.0e-13)
    }
  }
}

///|
test "a low confidence outlier does not drown a tiny but positive RMS" {
  let n = regression_axes()[0]
  let f = fit_weighted(0, [n, n, n], [0.1, 0.1, 0.0], [1.0, 0.5, 1.0e-60]).unwrap()
  close(f.weighted_rms() / 1.0e-31, 1.0 / 1.5.sqrt(), 1.0e-14)
}

///|
test "constant offsets do not inflate residuals for paired observations" {
  let ds : Array[Direction] = []
  let ys : Array[Double] = []
  for d in regression_axes() {
    ds.push(d)
    ds.push(d)
    ys.push(4.0e15 + 1.0)
    ys.push(4.0e15 - 1.0)
  }
  let f = fit_weighted(1, ds, ys, Array::make(12, 1.0)).unwrap()
  close(f.weighted_rms(), 1.0, 1.0e-14)
  close(f.spectrum().values()[0] / 4.0e15, (4.0 * @math.PI).sqrt(), 1.0e-14)
}

///|
test "opposite extreme outliers cannot erase the common fit offset" {
  let x = Direction::from_cartesian(1.0, 0.0, 0.0).unwrap()
  let nx = Direction::from_cartesian(-1.0, 0.0, 0.0).unwrap()
  let y = Direction::from_cartesian(0.0, 1.0, 0.0).unwrap()
  let z = Direction::from_cartesian(0.0, 0.0, 1.0).unwrap()
  let other = Direction::new(0.71, -0.53).unwrap()
  // Four equal, full-rank rows fix the field. The fifth has a weighted
  // deviation 2e308 * sqrt(1e-308 / 1e308) = 2, so RMS = 2 / sqrt(4).
  for l in [1, 0] {
    for d in [x, other] {
      for k in [1.0, -1.0, 0.5, -0.5] {
        for at in [4, 0, 2] {
          let ds = [x, nx, y, z]
          let vs = Array::make(4, k * 4.0e307)
          let ws = Array::make(4, 1.0e308)
          ds.insert(at, d)
          vs.insert(at, -k * 1.6e308)
          ws.insert(at, 1.0e-308)
          let r = fit_weighted(l, ds, vs, ws).unwrap()
          close(r.weighted_rms(), k.abs(), 1.0e-13)
          close(r.spectrum().mean() / 4.0e307, k, 1.0e-13)
          assert_eq(r.rank(), (l + 1) * (l + 1))
          ws[at] = -0.0
          let clean = fit_weighted(l, ds, vs, ws).unwrap()
          assert_eq(clean.weighted_rms(), 0.0)
          assert_eq(clean.diagonal_ratio(), r.diagonal_ratio())
        }
      }
    }
  }
}

///|
test "RMS keeps the full precision of a subnormal square root weight ratio" {
  let d = Direction::new(1.0, 0.0).unwrap()
  // RMS = 1e308 * sqrt(2^-1074/1e308) to working precision.
  let fit = fit_weighted(0, [d, d], [0.0, 1.0e308], [1.0e308, 0x1.0p-1074]).unwrap()
  close(fit.weighted_rms() / (1.0e154 * 0x1.0p-537), 1.0, 1.0e-13)
}

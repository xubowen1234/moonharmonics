///|
test "pivoted QR recovers independent analytic field under unequal weights" {
  let grid = SphereGrid::new(4).unwrap()
  let dirs : Array[Direction] = []
  let values : Array[Double] = []
  let weights : Array[Double] = []
  for i = 0; i < grid.size(); i = i + 1 {
    let d = grid.direction(i).unwrap()
    let (x, y, z) = d.cartesian()
    dirs.push(d)
    values.push(2.0 + x - 3.0 * y + z)
    weights.push((i % 7 + 1).to_double())
  }
  let fit = fit_weighted(2, dirs, values, weights).unwrap()
  let k = (4.0 * @math.PI / 3.0).sqrt()
  close(
    fit.spectrum().coefficient(0, 0).unwrap(),
    2.0 * (4.0 * @math.PI).sqrt(),
    1.0e-13,
  )
  close(fit.spectrum().coefficient(1, -1).unwrap(), 3.0 * k, 1.0e-13)
  close(fit.spectrum().coefficient(1, 1).unwrap(), -k, 1.0e-13)
  close(fit.weighted_rms(), 0.0, 1.0e-13)
  assert_eq(fit.rank(), 9)
  let scaled = weights.map(fn(w) { w * 1.0e250 })
  close(
    fit
    .spectrum()
    .distance(fit_weighted(2, dirs, values, scaled).unwrap().spectrum())
    .unwrap(),
    0.0,
    1.0e-12,
  )
  let identical = Array::make(9, dirs[0])
  assert_true(
    rejected(
      fit_weighted(2, identical, Array::make(9, 1.0), Array::make(9, 1.0)),
    ),
  )
  assert_true(
    rejected(fit_weighted(2, dirs, values, Array::make(grid.size(), 0.0))),
  )
  weights[0] = -1.0
  assert_true(rejected(fit_weighted(2, dirs, values, weights)))
}

///|
test "zero weight outliers cannot change fitted constant or nonzero residual" {
  let d = Direction::new(0.7, 0.2).unwrap()
  for scale in [1.0, 1.0e-200, 1.0e200] {
    let baseline = fit_weighted(0, [d, d], [scale, 3.0 * scale], [1.0, 1.0]).unwrap()
    for outlier in [1.0e308, -1.0e308] {
      for first in [true, false] {
        let dirs = [d, d, d]
        let ys = if first {
          [outlier, scale, 3.0 * scale]
        } else {
          [scale, 3.0 * scale, outlier]
        }
        let ws = if first { [-0.0, 1.0, 1.0] } else { [1.0, 1.0, 0.0] }
        let fitted = fit_weighted(0, dirs, ys, ws).unwrap()
        close(
          fitted.spectrum().coefficient(0, 0).unwrap() / scale,
          2.0 * (4.0 * @math.PI).sqrt(),
          1.0e-13,
        )
        close(fitted.weighted_rms() / scale, 1.0, 1.0e-13)
        close(fitted.diagonal_ratio(), baseline.diagonal_ratio(), 1.0e-14)
        assert_eq(fitted.rank(), 1)
      }
    }
  }
}

///|
test "fit residual norm preserves representable tiny errors" {
  let d = Direction::new(0.7, 0.2).unwrap()
  // The fit is zero by symmetry, but the RMS is not zero, even when squares underflow.
  let fitted = fit_weighted(0, [d, d], [-1.0e-200, 1.0e-200], [1.0, 1.0]).unwrap()
  close(fitted.weighted_rms() / 1.0e-200, 1.0, 1.0e-13)
}

///|
test "fit retains tiny positive weight with finite weighted contribution" {
  let d = Direction::new(0.7, 0.2).unwrap()
  let fitted = fit_weighted(0, [d, d], [0.0, 1.0e308], [1.0e308, 1.0e-308]).unwrap()
  // w2/w1 underflows, but sqrt(w2)/sqrt(w1) times y2 is one.
  close(fitted.weighted_rms(), 1.0, 1.0e-13)
  close(
    fitted.spectrum().coefficient(0, 0).unwrap() / 1.0e-308,
    (4.0 * @math.PI).sqrt(),
    1.0e-13,
  )
}

///|
test "zero weight rows preserve validation and do not manufacture rank" {
  let d = Direction::new(0.7, 0.2).unwrap()
  assert_true(rejected(fit_weighted(0, [d], [1.0], [0.0])))
  assert_true(rejected(fit_weighted(0, [d, d], [1.0, 0.0 / 0.0], [1.0, 0.0])))
  assert_true(rejected(fit_weighted(0, [d, d], [1.0, 1.0 / 0.0], [1.0, 0.0])))
  assert_true(
    rejected(
      fit_weighted(1, [d, d, d, d], [1.0, 2.0, 3.0, 1.0e308], [
        1.0, 1.0, 1.0, 0.0,
      ]),
    ),
  )
}

///|
test "fit handles finite large RMS without norm overflow" {
  let d = Direction::new(0.7, 0.2).unwrap()
  let ys = [
    1.0e308, -1.0e308, 1.0e308, -1.0e308, 1.0e308, -1.0e308, 1.0e308, -1.0e308,
  ]
  let fitted = fit_weighted(0, Array::make(8, d), ys, Array::make(8, 1.0)).unwrap()
  close(fitted.weighted_rms() / 1.0e308, 1.0, 1.0e-13)
}

///|
test "full rank noisy field is invariant to zero rows and common weight scaling" {
  let grid = SphereGrid::new(3).unwrap()
  let ds : Array[Direction] = []
  let ys : Array[Double] = []
  let ws : Array[Double] = []
  for i = 0; i < grid.size(); i = i + 1 {
    let d = grid.direction(i).unwrap()
    let (x, y, z) = d.cartesian()
    ds.push(d)
    ys.push(2.0 + x - 3.0 * y + z + 0.1 * @math.sin(i.to_double()))
    ws.push((i % 7 + 1).to_double())
  }
  let baseline = fit_weighted(2, ds, ys, ws).unwrap()
  assert_true(baseline.weighted_rms() > 0.001)
  let padded_ds = ds.copy()
  let padded_ys = ys.copy()
  let padded_ws = ws.copy()
  for _ in 0..<10 {
    padded_ds.push(Direction::new(0.0, 0.0).unwrap())
    padded_ys.push(1.0e308)
    padded_ws.push(0.0)
  }
  for scale in [1.0, 1.0e-300, 1.0e300] {
    let fitted = fit_weighted(
      2,
      padded_ds,
      padded_ys,
      padded_ws.map(fn(w) { w * scale }),
    ).unwrap()
    close(
      fitted.spectrum().distance(baseline.spectrum()).unwrap(),
      0.0,
      1.0e-12,
    )
    close(fitted.weighted_rms(), baseline.weighted_rms(), 1.0e-13)
    close(fitted.diagonal_ratio(), baseline.diagonal_ratio(), 1.0e-13)
    assert_eq(fitted.rank(), 9)
  }
}

///|
test "fit RMS stays finite when one residual exceeds Double range" {
  let d = Direction::new(0.7, 0.2).unwrap()
  let fitted = fit_weighted(0, [d, d, d], [1.0e308, 1.0e308, -1.7e308], [
    1.0, 1.0, 1.0,
  ]).unwrap()
  // Mean is 1e307. RMS / 1e308 = sqrt((0.9^2+0.9^2+1.8^2)/3).
  close(
    fitted.spectrum().coefficient(0, 0).unwrap() / 1.0e307,
    (4.0 * @math.PI).sqrt(),
    1.0e-13,
  )
  close(fitted.weighted_rms() / 1.0e308, 1.62.sqrt(), 1.0e-13)
}

///|
test "constant fit preserves tiny contributions in both row orders" {
  let direction = Direction::new(0.7, 0.2).unwrap()
  for sign in [-1.0, 1.0] {
    let fit = fit_weighted(
      0,
      [direction, direction, direction],
      [sign * 1.0e308, -1.0e308, 0.0],
      [1.0e-308, 0.0, 1.0e308],
    ).unwrap()
    close(
      fit.spectrum().values()[0] / 1.0e-308,
      sign * (4.0 * @math.PI).sqrt(),
      1.0e-13,
    )
    close(fit.weighted_rms(), 1.0, 1.0e-13)
  }
}

///|
test "constant fit retains a small mean between cancelling samples" {
  let direction = Direction::new(0.7, 0.2).unwrap()
  for
    values in [
      [1.0e100, 3.0, -1.0e100],
      [3.0, -1.0e100, 1.0e100],
      [-1.0e100, 1.0e100, 3.0],
    ] {
    let fit = fit_weighted(0, Array::make(3, direction), values, [1.0, 1.0, 1.0]).unwrap()
    close(fit.spectrum().mean(), 1.0, 1.0e-14)
    close(fit.weighted_rms() / 1.0e100, (2.0 / 3.0).sqrt(), 1.0e-14)
  }
}

///|
test "constant fit measures residuals relative to a common offset" {
  let d = Direction::new(0.7, 0.2).unwrap()
  let exact = fit_weighted(0, [d, d, d], [0.1, 0.1, 0.1], [1.0, 1.0, 1.0]).unwrap()
  assert_eq(exact.weighted_rms(), 0.0)
  let step = @math.scalbn(1.0, -52)
  for sign in [-1.0, 1.0] {
    let near = fit_weighted(
      0,
      [d, d, d],
      [sign, 1.0e308, sign * (1.0 + step)],
      [1.0, 0.0, 1.0],
    ).unwrap()
    assert_eq(near.weighted_rms(), step / 2.0)
  }
}

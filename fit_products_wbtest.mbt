///|
test "unequal weight cancellation survives permutations, scaling and zero rows" {
  let d = regression_axes()[0]
  let orders = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
  ]
  // The first two products cancel exactly. The last contributes 78 units
  // for a total weight of 78. Dividing by 39 before multiplying loses it.
  for p in [0x1.0p48, 0x1.0p49, 0x1.0p50, 0x1.0p1015] {
    let ys = [39.0 * p, -31.0 * p, 9.75]
    for scale in [0x1.0p-1074, 1.0, 0x1.0p1018] {
      let ws = [31.0 * scale, 39.0 * scale, 8.0 * scale]
      for order in orders {
        let v = order.map(i => ys[i])
        let w = order.map(i => ws[i])
        v.push(-1.7e308)
        w.push(0.0)
        let r = fit_weighted(0, Array::make(4, d), v, w).unwrap()
        close(r.spectrum().mean(), 1.0, 1.0e-14)
        close(r.weighted_rms() / p, (31.0 * 39.0 * 70.0 / 78.0).sqrt(), 1.0e-13)
      }
    }
  }
}

///|
test "the lower bits of each weighted product survive cancellation" {
  let d = regression_axes()[0]
  // (2^52+1)^2 - 2^52*(2^52+2) = 1, lost even with exact power-of-two scaling
  // if the two products are individually rounded to Double.
  let p = 0x1.0p52
  for sign in [1.0, -1.0] {
    let r = fit_weighted(0, [d, d], [sign * (p + 1.0), -sign * (p + 2.0)], [
      p + 1.0,
      p,
    ]).unwrap()
    close(r.spectrum().mean() * (2.0 * p), sign, 1.0e-14)
  }
}

///|
test "splitting a repeated observation preserves the field and within-group RMS" {
  let p = 0x1.0p49
  let a = 39.0 * p
  let b = -31.0 * p
  for degree in [0, 1, 4, 12] {
    let grid = SphereGrid::new(degree).unwrap()
    for split in [false, true] {
      let ds : Array[Direction] = []
      let ys : Array[Double] = []
      let ws : Array[Double] = []
      let values = if split { [a, b, b, b, 9.75] } else { [a, b, 9.75] }
      let weights = if split {
        [31.0, 13.0, 13.0, 13.0, 8.0]
      } else {
        [31.0, 39.0, 8.0]
      }
      for i in 0..<grid.size() {
        let dir = grid.direction(i).unwrap()
        for j in 0..<values.length() {
          ds.push(dir)
          ys.push(values[j])
          ws.push(weights[j])
        }
      }
      let r = fit_weighted(degree, ds, ys, ws).unwrap()
      assert_eq(r.rank(), (degree + 1) * (degree + 1))
      close(r.spectrum().mean(), 1.0, 1.0e-13)
      close(r.spectrum().rms().unwrap(), 1.0, 1.0e-13)
      close(r.weighted_rms() / p, (31.0 * 39.0 * 70.0 / 78.0).sqrt(), 1.0e-11)
    }
  }
}

///|
test "integer weight pairs preserve an analytically fixed mean" {
  let d = regression_axes()[0]
  let p = 0x1.0p49
  for u in 1..<=64 {
    for v in (u + 1)..<=64 {
      let a = u.to_double()
      let b = v.to_double()
      let f = fit_weighted(0, [d, d, d], [b * p, -a * p, a + b + 1.0], [
        a, b, 1.0,
      ]).unwrap()
      close(f.spectrum().mean(), 1.0, 1.0e-14)
    }
  }
}

///|
test "a repeated north-pole group drives the correct nonconstant field" {
  let axes = regression_axes()
  let p = 0x1.0p49
  let ys = [39.0 * p, -31.0 * p, 9.75]
  let ws = [31.0, 39.0, 8.0]
  let ds = Array::make(3, axes[0])
  for j in 1..<axes.length() {
    ds.push(axes[j])
    ys.push(0.0)
    ws.push(78.0)
  }
  // Equal total weight at each axis; only the north-pole mean is nonzero.
  // The normal equations for A + B*z give 6*A = 1, 2*B = 1.
  let f = fit_weighted(1, ds, ys, ws).unwrap()
  for axis in axes {
    let (_, _, z) = axis.cartesian()
    close(f.spectrum().evaluate(axis).unwrap(), 1.0 / 6.0 + z / 2.0, 1.0e-14)
  }
}

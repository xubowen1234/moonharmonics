///|
test "round weighted residuals only after accumulating their norm" {
  let n = Direction::new(0.0, 0.0).unwrap()
  for (k, units) in [(2, 1.0), (4, 1.0), (1024, 16.0)] {
    let weights = Array::make(k + 1, 0x1.0p-1000)
    let values = Array::make(k + 1, 0x1.0p-575)
    weights[0] = 1.0
    values[0] = 0.0
    let f = fit_weighted(0, Array::make(k + 1, n), values, weights).unwrap()
    // |y| sqrt(k*w)/(1+k*w); one individual weighted term rounds to zero.
    assert_eq(f.weighted_rms() / 0x1.0p-1074, units)
  }
}

///|
test "repeat measurements preserve the weighted signal and within-group scatter" {
  let grid = SphereGrid::new(1).unwrap()
  for a in [1.0e18, 1.0e90] {
    for triple in [[a, 1.0, -a], [-a, a, 1.0], [1.0, -a, a]] {
      let ds : Array[Direction] = []
      let ys : Array[Double] = []
      let ws : Array[Double] = []
      for v in triple {
        for i in 0..<grid.size() {
          ds.push(grid.direction(i).unwrap())
          ys.push(v)
          ws.push(if v == 1.0 { 2.0 } else { 1.0 })
        }
      }
      let f = fit_weighted(1, ds, ys, ws).unwrap()
      close(f.spectrum().mean(), 0.5, 1.0e-14)
      for i in 1..<4 {
        close(f.spectrum().values()[i], 0.0, 1.0e-14)
      }
      close(f.weighted_rms() / a, 0.5.sqrt(), 1.0e-14)
    }
  }
}

///|
test "projection keeps the low term across every split and permutation" {
  let grid = SphereGrid::oversampled(0, 1, 3).unwrap()
  let a = 1.0e17
  for
    xs in [
      [a, 1.0, -a],
      [a, -a, 1.0],
      [1.0, a, -a],
      [1.0, -a, a],
      [-a, a, 1.0],
      [-a, 1.0, a],
    ] {
    for cut in [1, 2] {
      let all = ProjectionAccumulator::new(0).unwrap()
      let left = ProjectionAccumulator::new(0).unwrap()
      let right = ProjectionAccumulator::new(0).unwrap()
      for i in 0..<3 {
        let d = grid.direction(i).unwrap()
        let w = grid.weight(i).unwrap()
        all.push(d, xs[i], w).unwrap()
        let block = if i < cut { left } else { right }
        block.push(d, xs[i], w).unwrap()
      }
      let before = right.spectrum().unwrap().mean()
      left.merge(right).unwrap()
      assert_eq(before, right.spectrum().unwrap().mean())
      assert_eq(left.samples(), 3)
      close(left.spectrum().unwrap().mean(), 1.0 / 3.0, 1.0e-15)
      close(all.spectrum().unwrap().mean(), 1.0 / 3.0, 1.0e-15)
      close(grid.analyze(xs).unwrap().mean(), 1.0 / 3.0, 1.0e-15)
    }
  }
}

///|
test "ring corrections survive cancellation across latitudes" {
  let grid = SphereGrid::oversampled(0, 2, 2).unwrap()
  let xs = [1.0e20, 1.0, -1.0e20, 0.0]
  close(grid.analyze(xs).unwrap().mean(), 0.25, 1.0e-15)
}

///|
test "Cartesian offsets survive angle rounding at south pole and longitude seams" {
  let south = Direction::new(@math.PI, 0.0).unwrap()
  let dipole = Spectrum::new(1, [0.0, 0.0, 0.0, 1.0e20]).unwrap()
  let k = (3.0 / (4.0 * @math.PI)).sqrt()
  for eps in [-1.0e-20, 1.0e-20] {
    let q = Direction::from_cartesian(eps, 0.0, -1.0).unwrap()
    close(q.distance(south) / eps.abs(), 1.0, 1.0e-14)
    close(dipole.evaluate(q).unwrap(), -k * eps * 1.0e20, 1.0e-14)
    let (_, _, gz) = dipole.gradient(q).unwrap().components()
    close(gz, -k * eps * 1.0e20, 1.0e-14)
    let (x, _, _) = south.rotate_zyz(0.0, eps, 0.0).unwrap().cartesian()
    close(x / eps, -1.0, 1.0e-14)
    let p = Direction::from_cartesian(-1.0, eps, eps).unwrap()
    close(real_harmonic(1, -1, p).unwrap() / eps, -k, 1.0e-14)
    close(real_harmonic(1, 0, p).unwrap() / eps, k, 1.0e-14)
    close(
      real_harmonic(2, -2, p).unwrap() / eps,
      -(15.0 / (4.0 * @math.PI)).sqrt(),
      1.0e-14,
    )
  }
}

///|
test "y rotation keeps independent sectors at unrelated scales" {
  for beta in [0.5, -2.5, 1.0e-10] {
    let mixed = Spectrum::new(1, [0.0, 1.0e-20, 0.0, 1.0e308]).unwrap()
    close(mixed.rotate_y(beta).unwrap().values()[1] / 1.0e-20, 1.0, 1.0e-14)
    let swapped = Spectrum::new(1, [0.0, 1.0e308, 1.0e-20, 0.0]).unwrap()
    close(
      swapped.rotate_y(beta).unwrap().values()[2] / 1.0e-20,
      @math.cos(beta),
      1.0e-14,
    )
  }
}

///|
test "streaming and merged projection round subnormal modes only on snapshot" {
  let d = Direction::new(0.0, 0.0).unwrap()
  let unit = 0x1.0p-1074
  for n in [11, 32, 257] {
    let g = SphereGrid::oversampled(0, 1, n).unwrap()
    let left = ProjectionAccumulator::new(0).unwrap()
    let right = ProjectionAccumulator::new(0).unwrap()
    left.push(d, 1.0e90, 1.0).unwrap()
    for i in 0..<n {
      let block = if i % 2 == 0 { left } else { right }
      block.push(d, 2.0 * unit, g.weight(i).unwrap()).unwrap()
    }
    left.merge(right).unwrap()
    left.push(d, -1.0e90, 1.0).unwrap()
    // round(2*sqrt(4*pi)) = 7; doubling the unrounded sum gives 14.
    assert_eq(left.spectrum().unwrap().values()[0] / unit, 7.0)
    left.merge(left).unwrap()
    assert_eq(left.spectrum().unwrap().values()[0] / unit, 14.0)
  }
}

///|
test "tiny fitted offsets are not rounded before normalization or residuals" {
  let u = 0x1.0p-1074
  let d = Direction::new(0.0, 0.0).unwrap()
  let axes = [
    d,
    Direction::new(@math.PI, 0.0).unwrap(),
    Direction::new(@math.PI / 2.0, 0.0).unwrap(),
    Direction::new(@math.PI / 2.0, @math.PI / 2.0).unwrap(),
  ]
  for l in [0, 1] {
    let ds = [d]
    let ys = [1.0e308]
    let ws = [0.0]
    for axis in axes {
      for y in [u, 0.0, 0.0] {
        ds.push(axis)
        ys.push(y)
        ws.push(1.0)
      }
    }
    let f = fit_weighted(l, ds, ys, ws).unwrap()
    // DC = sqrt(4*pi)*u/3 and RMS = sqrt(2)*u/3.
    assert_eq(f.spectrum().values()[0] / u, 1.0)
    assert_eq(f.weighted_rms(), 0.0)
    assert_eq(ys[1], u)
  }
}

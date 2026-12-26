///|
test "tiny longitudes retain the zonal tangent component before amplitude scaling" {
  // For f=A*Y10 the tangential projection of the constant ambient
  // gradient has y component -A*sqrt(3/(4*pi))*z*y.
  for a in [0x1.0p60, -0x1.0p900] {
    let f = Spectrum::new(1, [0.0, 0.0, a, 0.0]).unwrap()
    for t in [3.0 * @math.PI / 8.0, 5.0 * @math.PI / 8.0, 0.1, 1.0] {
      for p in [0x1.0p-1074, -0x1.0p-1074, 0x1.8p-1073, -0x1.0p-1040, 1.0e-280] {
        let direct = Direction::new(t, p).unwrap()
        let turned = Direction::new(t, 0.0)
          .unwrap()
          .rotate_zyz(p, 0.0, 0.0)
          .unwrap()
        let expected = -(a * p) *
          (3.0 / (4.0 * @math.PI)).sqrt() *
          @math.sin(t) *
          @math.cos(t)
        for d in [direct, turned] {
          let (_, gy, _) = f.gradient(d).unwrap().components()
          assert_true((gy / expected - 1.0).abs() < 1.0e-13)
        }
      }
    }
  }
}

///|
test "quarter turns preserve the tiny projected x gradient" {
  let a = 0x1.0p60
  let f = Spectrum::new(1, [0.0, 0.0, a, 0.0]).unwrap()
  let t = 3.0 * @math.PI / 8.0
  for p in [0x1.0p-1074, -0x1.0p-1074] {
    let point = Direction::new(t, p).unwrap()
    for sign in [-1.0, 1.0] {
      let q = point.rotate_zyz(sign * @math.PI / 2.0, 0.0, 0.0).unwrap()
      let (gx, _, _) = f.gradient(q).unwrap().components()
      let expected = sign * (a * p) * (3.0 / (32.0 * @math.PI)).sqrt()
      assert_true((gx / expected - 1.0).abs() < 1.0e-13)
    }
  }
}

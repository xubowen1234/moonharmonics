///|
test "splitting a weight cannot overflow an otherwise finite centered spectrum" {
  for degree in [0, 1] {
    for sign in [1.0, -1.0] {
      let a = sign * 0x1.0p1023
      for count in [1, 12, 24] {
        let ds : Array[Direction] = []
        let ys : Array[Double] = []
        let ws : Array[Double] = []
        for d in regression_axes() {
          ds.push(d)
          ys.push(a)
          ws.push(1.0)
          for _ in 0..<count {
            ds.push(d)
            ys.push(0.0)
            ws.push(3.0 / count.to_double())
          }
        }
        let fit = fit_weighted(degree, ds, ys, ws).unwrap()
        assert_eq(fit.rank(), (degree + 1) * (degree + 1))
        close(fit.spectrum().mean() / a, 0.25, 1.0e-14)
        close(fit.weighted_rms() / a.abs(), 3.0.sqrt() / 4.0, 1.0e-14)
      }
    }
  }
}

///|
test "splitting opposite observations cannot turn on destructive centering" {
  for degree in [0, 1] {
    for count in [1, 16, 32] {
      for a in [0x1.0p55, -0x1.0p55, 0x1.0p1000] {
        let ds : Array[Direction] = []
        let ys : Array[Double] = []
        let ws : Array[Double] = []
        for d in regression_axes() {
          ds.push(d)
          ys.push(a)
          ws.push(16.0)
          for _ in 0..<count {
            ds.push(d)
            ys.push(-a)
            ws.push(16.0 / count.to_double())
          }
          ds.push(d)
          ys.push(33.0)
          ws.push(1.0)
        }
        let fit = fit_weighted(degree, ds, ys, ws).unwrap()
        close(fit.spectrum().mean(), 1.0, 1.0e-14)
        close(fit.weighted_rms() / a.abs(), (32.0 / 33.0).sqrt(), 1.0e-14)
      }
    }
  }
}
